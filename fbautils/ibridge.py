"""
ibridge — Metabolite-centric target identification for metabolic engineering.

Reimplementation of iBridge (KAIST Systems Biology, Sang Yup Lee's lab)
using COBRApy.  Identifies overexpression, downregulation, and heterologous
reaction candidates by analysing how reaction fluxes co-vary with a target
product across a production envelope sweep.

Three sequential modules:

1. **MetScore** (`run_metscore`) — sweep target flux, collect MOMA-based flux
   distributions, compute per-metabolite covariance scores.
2. **Bridge reaction identification** (`find_bridge_reactions`) — find reactions
   in the host or a universal model that bridge negative- and
   positive-covariance metabolites.
3. **Deduplication & summary** (`summarize_candidates`) — remove stoichiometric
   duplicates, annotate Native vs Heterologous.

Typical usage::

    import cobra
    from fbautils.ibridge import run_metscore, find_bridge_reactions, summarize_candidates

    model = cobra.io.load_model("textbook")
    flux_df, corr, cov, metscore = run_metscore(model, "Biomass_Ecoli_core",
                                                  "EX_succ_e")
    up, down = find_bridge_reactions(model, universal, metscore, corr, cov)
    final = summarize_candidates(up, down, model)

Reference
---------
Kim, J. *et al.* (2017). iBridge: a metabolite-centric approach for
identifying metabolic engineering targets. *Metabolic Engineering*.
"""

import os
import warnings
from typing import Dict, Optional, Set, Tuple

import numpy as np
import pandas as pd

from cobra import Model
from cobra.flux_analysis import pfba, moma

_DEFAULT_EXCLUDED: Set[str] = {
    "h_c", "h2o_c", "atp_c", "adp_c", "pi_c",
    "nadh_c", "nad_c", "nadph_c", "nadp_c",
    "co2_c", "o2_c", "nh4_c", "ppi_c",
}


# ---------------------------------------------------------------------------
# Module 1: MetScore
# ---------------------------------------------------------------------------

def run_metscore(
    model: Model,
    biomass_rxn: str,
    target_rxn: str,
    constraints: Optional[Dict[str, Tuple[float, float]]] = None,
    steps: int = 10,
    output_dir: Optional[str] = None,
) -> Tuple[pd.DataFrame, pd.Series, pd.Series, pd.DataFrame]:
    """Sweep target product flux and compute per-metabolite covariance scores.

    At each step the target flux is constrained to a narrow window, biomass is
    maximised, then biomass is constrained to ~95 % of its optimum and linear
    MOMA is used to find the flux distribution closest to the unconstrained
    wild-type.  Pairwise covariance and Pearson correlation of each reaction's
    absolute flux against the target reaction are computed, then aggregated
    per-metabolite into a *MetScore* — the sum of absolute covariances of all
    reactions that consume that metabolite.

    Parameters
    ----------
    model : cobra.Model
        The metabolic model.  Its solver setting is respected.
    biomass_rxn : str
        Reaction ID of the biomass objective.
    target_rxn : str
        Reaction ID of the target product (typically an exchange reaction).
    constraints : dict, optional
        Additional flux constraints ``{rxn_id: (lb, ub)}``.  Applied at every
        sweep step (e.g. gene knockouts).
    steps : int
        Number of linearly spaced target-flux levels (default 10).
    output_dir : str, optional
        If provided, write CSVs to this directory matching the original iBridge
        naming convention.

    Returns
    -------
    flux_df : pandas.DataFrame
        Flux distributions (reactions × steps).
    corr_series : pandas.Series
        Pearson correlation of each reaction's absolute flux with the target
        reaction across the sweep.
    cov_series : pandas.Series
        Covariance of each reaction's absolute flux with the target reaction.
    metscore_df : pandas.DataFrame
        MetScore per metabolite (index = metabolite ID, column = target
        reaction ID).
    """
    if constraints is None:
        constraints = {}

    # Wild-type reference: pFBA gives a unique, flux-minimised solution.
    with model:
        for rxn_id, (lb, ub) in constraints.items():
            model.reactions.get_by_id(rxn_id).bounds = (lb, ub)
        model.objective = biomass_rxn
        wt_solution = pfba(model)

    # Target flux range under the given constraints.
    with model:
        for rxn_id, (lb, ub) in constraints.items():
            model.reactions.get_by_id(rxn_id).bounds = (lb, ub)
        model.objective = target_rxn
        model.objective_direction = "max"
        max_target = model.slim_optimize()

    with model:
        for rxn_id, (lb, ub) in constraints.items():
            model.reactions.get_by_id(rxn_id).bounds = (lb, ub)
        model.objective = target_rxn
        model.objective_direction = "min"
        min_target = model.slim_optimize()

    if np.isnan(max_target) or np.isnan(min_target):
        raise RuntimeError(
            f"Could not determine target flux range for '{target_rxn}'. "
            "Check that the model is feasible under the given constraints."
        )

    target_levels = np.linspace(min_target, max_target, steps)
    flux_distributions: Dict[float, Dict[str, float]] = {}

    for i, level in enumerate(target_levels, 1):
        try:
            with model:
                for rxn_id, (lb, ub) in constraints.items():
                    model.reactions.get_by_id(rxn_id).bounds = (lb, ub)

                # Constrain target to a ±5 % window around the sweep value.
                # min/max ensure correct bound ordering for negative levels.
                lo_t = min(level * 0.95, level * 1.05)
                hi_t = max(level * 0.95, level * 1.05)
                model.reactions.get_by_id(target_rxn).bounds = (lo_t, hi_t)
                model.objective = biomass_rxn
                model.objective_direction = "max"
                growth = model.slim_optimize()

                if np.isnan(growth):
                    warnings.warn(
                        f"Step {i}/{steps}: biomass optimisation infeasible "
                        f"at target level {level:.6g}, skipping."
                    )
                    continue

                # Constrain biomass to a ±5 % window around the optimum.
                lo_g = min(growth * 0.95, growth * 1.05)
                hi_g = max(growth * 0.95, growth * 1.05)
                model.reactions.get_by_id(biomass_rxn).bounds = (lo_g, hi_g)

                moma_sol = moma(model, solution=wt_solution, linear=True)
                flux_distributions[level] = dict(moma_sol.fluxes)

            if abs(flux_distributions[level].get(biomass_rxn, 0.0)) <= 1e-6:
                break
        except Exception as exc:
            warnings.warn(
                f"Step {i}/{steps}: failed at target level {level:.6g} "
                f"({exc!r}), skipping."
            )

    if not flux_distributions:
        raise RuntimeError(
            "No feasible flux distributions were obtained.  Check model "
            "feasibility, solver, and constraint settings."
        )

    flux_df = pd.DataFrame.from_dict(flux_distributions)

    # Correlation and covariance of absolute fluxes across the sweep.
    abs_T = flux_df.abs().T
    corr_matrix = abs_T.corr()
    cov_matrix = abs_T.cov()

    model_rxn_ids = [r.id for r in model.reactions]
    present = [r for r in model_rxn_ids if r in corr_matrix.index]
    corr_series = corr_matrix.loc[present, target_rxn]
    cov_series = cov_matrix.loc[present, target_rxn]
    corr_series.name = target_rxn
    cov_series.name = target_rxn

    # MetScore: per-metabolite sum of |covariance| over consuming reactions.
    metscore = _compute_metscore(model, cov_series, target_rxn)
    metscore_df = pd.DataFrame(metscore, columns=[target_rxn])

    if output_dir is not None:
        os.makedirs(output_dir, exist_ok=True)
        corr_series.to_csv(os.path.join(output_dir, f"corr_{target_rxn}.csv"))
        cov_series.to_csv(os.path.join(output_dir, f"cov_{target_rxn}.csv"))
        metscore_df.to_csv(
            os.path.join(output_dir, f"MetScore_{target_rxn}.csv")
        )

    return flux_df, corr_series, cov_series, metscore_df


def _compute_metscore(
    model: Model,
    cov_series: pd.Series,
    target_rxn: str,
) -> pd.Series:
    """Sum of absolute covariance for reactions consuming each metabolite.

    A metabolite's MetScore captures how strongly the fluxes through its
    consuming reactions co-vary with the target product flux.  Only reactions
    where the metabolite appears as a *reactant* (i.e. is consumed)
    contribute.
    """
    scores: Dict[str, float] = {}
    for met in model.metabolites:
        total = 0.0
        for rxn in met.reactions:
            if met in rxn.reactants and rxn.id in cov_series.index:
                total += abs(cov_series.get(rxn.id, 0.0))
        scores[met.id] = total
    return pd.Series(scores, name=target_rxn)


# ---------------------------------------------------------------------------
# Module 2: Bridge reaction identification
# ---------------------------------------------------------------------------

def find_bridge_reactions(
    model: Model,
    universal_model: Model,
    metscore_df: pd.DataFrame,
    corr_series: pd.Series,
    cov_series: pd.Series,
    corr_threshold: float = 0.0,
    cov_threshold: float = 0.1,
    excluded_metabolites: Optional[Set[str]] = None,
    output_dir: Optional[str] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Identify bridge reactions connecting negative and positive metabolites.

    Reactions that convert a *negative*-covariance metabolite (reactant) into a
    *positive*-covariance metabolite (product) are overexpression candidates
    (*up*).  Reactions doing the reverse are downregulation candidates (*down*).
    Reactions found only in the universal model are flagged as heterologous.

    Parameters
    ----------
    model : cobra.Model
        The host metabolic model.
    universal_model : cobra.Model
        A universal reaction database (e.g. BiGG universal model).
    metscore_df : pandas.DataFrame
        MetScore table from :func:`run_metscore`.
    corr_series : pandas.Series
        Per-reaction Pearson correlation from :func:`run_metscore`.
    cov_series : pandas.Series
        Per-reaction covariance from :func:`run_metscore`.
    corr_threshold : float
        Minimum absolute correlation for a reaction to be classified as
        positive or negative (default 0.0).
    cov_threshold : float
        Minimum absolute covariance for a reaction to be classified as
        positive or negative (default 0.1).
    excluded_metabolites : set of str, optional
        Currency metabolites to ignore when pairing.  Defaults to
        :data:`_DEFAULT_EXCLUDED`.
    output_dir : str, optional
        If provided, write candidate CSVs here.

    Returns
    -------
    up_candidates_df : pandas.DataFrame
        Overexpression / heterologous insertion candidates.
    down_candidates_df : pandas.DataFrame
        Downregulation candidates.
    """
    if excluded_metabolites is None:
        excluded_metabolites = _DEFAULT_EXCLUDED

    target_rxn = cov_series.name

    # --- classify reactions as positive or negative -----------------------
    pos_rxns = set(
        corr_series[(corr_series > corr_threshold)].index
    ) & set(
        cov_series[(cov_series > cov_threshold)].index
    )
    neg_rxns = set(
        corr_series[(corr_series < -corr_threshold)].index
    ) & set(
        cov_series[(cov_series < -cov_threshold)].index
    )

    # --- classify metabolites by dominant score direction ------------------
    positive_mets, negative_mets, pos_scores, neg_scores = (
        _classify_metabolites(
            model, pos_rxns, neg_rxns, cov_series, excluded_metabolites,
        )
    )

    # --- reaction-metabolite lookup tables ---------------------------------
    host_rxn_info = _reaction_met_sets(model)
    # Universal model: restrict to cytosol-only reactions.
    uni_rxn_info = _reaction_met_sets_cytosol(universal_model)

    host_rxn_ids = {r.id for r in model.reactions}

    # --- find bridge reactions --------------------------------------------
    up_records = _find_bridges(
        negative_mets, positive_mets, neg_scores, pos_scores,
        host_rxn_info, uni_rxn_info, host_rxn_ids,
        corr_series, cov_series,
        direction="up",
    )
    down_records = _find_bridges(
        positive_mets, negative_mets, pos_scores, neg_scores,
        host_rxn_info, uni_rxn_info, host_rxn_ids,
        corr_series, cov_series,
        direction="down",
    )

    up_df = pd.DataFrame(up_records) if up_records else pd.DataFrame(
        columns=_CANDIDATE_COLUMNS
    )
    down_df = pd.DataFrame(down_records) if down_records else pd.DataFrame(
        columns=_CANDIDATE_COLUMNS
    )

    if output_dir is not None:
        os.makedirs(output_dir, exist_ok=True)
        up_df.to_csv(
            os.path.join(output_dir,
                         f"bridge_up_{target_rxn}.csv"),
            index=False,
        )
        down_df.to_csv(
            os.path.join(output_dir,
                         f"bridge_down_{target_rxn}.csv"),
            index=False,
        )

    return up_df, down_df


_CANDIDATE_COLUMNS = [
    "reactant_met", "product_met", "reactant_score", "product_score",
    "reaction_id", "equation", "source", "corr", "cov",
]


def _classify_metabolites(
    model, pos_rxns, neg_rxns, cov_series, excluded,
):
    """Classify cytosol metabolites as positive or negative covariance.

    For each metabolite, the *positive score* is the sum of covariances of
    positively classified reactions that consume it, and the *negative score*
    is the analogous sum for negatively classified reactions.  The metabolite
    is assigned to whichever direction has larger absolute score.
    """
    positive_mets: Set[str] = set()
    negative_mets: Set[str] = set()
    pos_scores: Dict[str, float] = {}
    neg_scores: Dict[str, float] = {}

    for met in model.metabolites:
        if met.id in excluded:
            continue
        # Only consider cytosol metabolites (compartment suffix '_c').
        if not met.id.endswith("_c"):
            continue

        p_score = 0.0
        n_score = 0.0
        for rxn in met.reactions:
            if met not in rxn.reactants:
                continue
            if rxn.id in pos_rxns:
                p_score += cov_series.get(rxn.id, 0.0)
            if rxn.id in neg_rxns:
                n_score += cov_series.get(rxn.id, 0.0)

        # Normalise by sqrt(1 + number of consuming reactions).
        n_consuming = sum(1 for r in met.reactions if met in r.reactants)
        denom = np.sqrt(1 + n_consuming)
        p_score /= denom
        n_score /= denom

        if abs(p_score) > abs(n_score):
            positive_mets.add(met.id)
            pos_scores[met.id] = p_score
        elif abs(n_score) > 0:
            negative_mets.add(met.id)
            neg_scores[met.id] = n_score

    return positive_mets, negative_mets, pos_scores, neg_scores


def _reaction_met_sets(model):
    """Build list of (reactant_ids, product_ids, rxn_id, equation) tuples."""
    info = []
    for rxn in model.reactions:
        reactants = [m.id for m in rxn.reactants]
        products = [m.id for m in rxn.products]
        info.append((reactants, products, rxn.id, rxn.reaction))
    return info


def _reaction_met_sets_cytosol(model):
    """Same as _reaction_met_sets but restricted to cytosol-only reactions."""
    info = []
    for rxn in model.reactions:
        reactants = [m.id for m in rxn.reactants]
        products = [m.id for m in rxn.products]
        compartments = set()
        for mid in reactants + products:
            # BiGG universal metabolite IDs typically end with a compartment
            # tag like '_c' or '_e'.  Extract the last two characters.
            compartments.add(mid[-2:] if len(mid) >= 2 else "")
        if len(compartments) == 1 and "c_" in compartments:
            info.append((reactants, products, rxn.id, rxn.reaction))
    return info


def _met_matches(host_met_id: str, universal_met_id: str) -> bool:
    """Check whether a host metabolite ID matches a universal model met ID.

    The BiGG universal model sometimes uses metabolite IDs with extra suffixes
    beyond the compartment tag.  The original iBridge matches by checking
    whether ``host_id + '_'`` is a prefix of the universal ID.  This handles
    the common case where the universal ID is identical to the host ID (an
    exact match is also accepted).
    """
    if host_met_id == universal_met_id:
        return True
    return universal_met_id.startswith(host_met_id + "_")


def _find_bridges(
    from_mets, to_mets, from_scores, to_scores,
    host_rxn_info, uni_rxn_info, host_rxn_ids,
    corr_series, cov_series,
    direction,
):
    """Find reactions that convert a *from* metabolite into a *to* metabolite.

    For 'up' direction: from = negative, to = positive (overexpression).
    For 'down' direction: from = positive, to = negative (downregulation).
    """
    records = []

    for from_met in from_mets:
        for to_met in to_mets:
            # --- host model ---
            for reactants, products, rxn_id, equation in host_rxn_info:
                if from_met in reactants and to_met in products:
                    corr_val = (
                        float(corr_series.loc[rxn_id])
                        if rxn_id in corr_series.index else np.nan
                    )
                    cov_val = (
                        float(cov_series.loc[rxn_id])
                        if rxn_id in cov_series.index else np.nan
                    )
                    records.append({
                        "reactant_met": from_met,
                        "product_met": to_met,
                        "reactant_score": from_scores.get(from_met, 0.0),
                        "product_score": to_scores.get(to_met, 0.0),
                        "reaction_id": rxn_id,
                        "equation": equation,
                        "source": "Native",
                        "corr": corr_val,
                        "cov": cov_val,
                    })

            # --- universal model (suffix-stripping match) ---
            for reactants, products, rxn_id, equation in uni_rxn_info:
                if rxn_id in host_rxn_ids:
                    continue
                r_match = any(
                    _met_matches(from_met, r) for r in reactants
                )
                p_match = any(
                    _met_matches(to_met, p) for p in products
                )
                if r_match and p_match:
                    records.append({
                        "reactant_met": from_met,
                        "product_met": to_met,
                        "reactant_score": from_scores.get(from_met, 0.0),
                        "product_score": to_scores.get(to_met, 0.0),
                        "reaction_id": rxn_id,
                        "equation": equation,
                        "source": "Heterologous",
                        "corr": np.nan,
                        "cov": np.nan,
                    })

    return records


# ---------------------------------------------------------------------------
# Module 3: Deduplication & summary
# ---------------------------------------------------------------------------

def summarize_candidates(
    up_df: pd.DataFrame,
    down_df: pd.DataFrame,
    model: Model,
    excluded_metabolites: Optional[Set[str]] = None,
    output_dir: Optional[str] = None,
) -> pd.DataFrame:
    """Deduplicate and merge candidate DataFrames.

    Duplicates are identified by stoichiometric matching: two reactions are
    considered duplicates if, after removing currency metabolites, one's
    reactant and product sets are subsets of the other's (in either direction).

    Parameters
    ----------
    up_df : pandas.DataFrame
        Overexpression candidates from :func:`find_bridge_reactions`.
    down_df : pandas.DataFrame
        Downregulation candidates from :func:`find_bridge_reactions`.
    model : cobra.Model
        The host model (used to build the known-reaction reference set).
    excluded_metabolites : set of str, optional
        Currency metabolites to strip before comparing stoichiometry.
        Defaults to :data:`_DEFAULT_EXCLUDED`.
    output_dir : str, optional
        If provided, write the final summary CSV here.

    Returns
    -------
    pandas.DataFrame
        Deduplicated, annotated candidate table with a ``direction`` column
        (``'up'`` or ``'down'``).
    """
    if excluded_metabolites is None:
        excluded_metabolites = _DEFAULT_EXCLUDED

    # Build known-reaction stoichiometry from the host model.
    known: Dict[str, Tuple[set, set]] = {}
    for rxn in model.reactions:
        r_set = {m.id for m in rxn.reactants} - excluded_metabolites
        p_set = {m.id for m in rxn.products} - excluded_metabolites
        known[rxn.id] = (r_set, p_set)

    up = up_df.copy()
    up["direction"] = "up"
    down = down_df.copy()
    down["direction"] = "down"
    combined = pd.concat([up, down], ignore_index=True)

    if combined.empty:
        return combined

    keep_mask = []
    for _, row in combined.iterrows():
        equation = row.get("equation", "")
        r_set, p_set = _parse_equation(equation, excluded_metabolites)
        keep_mask.append(
            not _is_duplicate(r_set, p_set, known, excluded_metabolites)
        )

    result = combined.loc[keep_mask].reset_index(drop=True)

    if output_dir is not None:
        os.makedirs(output_dir, exist_ok=True)
        result.to_csv(
            os.path.join(output_dir, "bridge_summary.csv"), index=False,
        )

    return result


def _parse_equation(equation: str, excluded: Set[str]) -> Tuple[set, set]:
    """Extract non-currency reactant and product sets from a reaction string.

    Handles COBRApy-style reaction strings using ``-->`` / ``<--`` / ``<=>``
    as well as the ``--`` separator from the original iBridge.
    """
    eq = equation.replace("<=>", "--").replace("-->", "--").replace("<--", "--")
    eq = eq.replace(">", "").replace("<", "")
    parts = eq.split("--")
    if len(parts) != 2:
        return set(), set()

    def _extract_mets(side: str) -> set:
        mets = set()
        for token in side.strip().split(" + "):
            token = token.strip()
            # Drop stoichiometric coefficients (e.g. "2.0 h_c").
            pieces = token.split()
            met_id = pieces[-1] if pieces else token
            if met_id and met_id not in excluded:
                mets.add(met_id)
        return mets

    return _extract_mets(parts[0]), _extract_mets(parts[1])


def _is_duplicate(
    r_set: set,
    p_set: set,
    known: Dict[str, Tuple[set, set]],
    excluded: Set[str],
) -> bool:
    """Check whether (r_set, p_set) is a stoichiometric duplicate of a known reaction."""
    if not r_set and not p_set:
        return False
    for _, (kr, kp) in known.items():
        if r_set.issubset(kr) and p_set.issubset(kp):
            return True
        if p_set.issubset(kr) and r_set.issubset(kp):
            return True
    return False
