"""Associate niche abundance with pseudo-progression scores.

Donor-level analysis: for each donor, the abundance (fraction) of each
niche is correlated with the donor's pseudo-progression score. A
label-shuffle permutation test on the scores provides a null p-value.
Associations only -- no causal claims.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def niche_progression_association(
    niche_labels: np.ndarray,
    donor_ids: np.ndarray,
    scores: pd.Series,
    n_permutations: int = 1000,
    seed: int = 0,
) -> pd.DataFrame:
    """Correlate per-donor niche abundance with pseudo-progression scores.

    Args:
        niche_labels: Niche label per cell.
        donor_ids: Donor identifier per cell (same length as
            ``niche_labels``).
        scores: Pseudo-progression score per donor, indexed by donor id.
        n_permutations: Number of score permutations for the null
            distribution.
        seed: RNG seed.

    Returns:
        ``pandas.DataFrame`` with one row per niche and columns
        ``spearman_r``, ``p_value`` (permutation-based, two-sided), and
        ``n_donors``. Multiple-testing correction is left to the caller
        (e.g. Benjamini-Hochberg). Both ``spearman_r`` and ``p_value`` are
        ``NaN`` when the correlation is undefined -- a constant score or
        abundance column leaves the Spearman coefficient undefined -- because
        no permutation p-value exists for an association that was never
        measured.

    Raises:
        ValueError: If ``scores`` has no entry for one or more donors
            present in ``donor_ids``.
    """
    niche_labels = np.asarray(niche_labels)
    donor_ids = pd.Series(np.asarray(donor_ids))
    df = pd.DataFrame({"donor": donor_ids, "niche": niche_labels})
    abundance = (
        df.groupby(["donor", "niche"]).size().unstack(fill_value=0)
    )
    abundance = abundance.div(abundance.sum(axis=1), axis=0)
    missing = set(abundance.index) - set(scores.index)
    if missing:
        raise ValueError(f"scores missing for donors: {sorted(missing)}")

    s = scores.loc[abundance.index].to_numpy(dtype=float)
    rng = np.random.default_rng(seed)
    rows = []
    for niche in abundance.columns:
        a = abundance[niche].to_numpy(dtype=float)
        r_obs = stats.spearmanr(a, s).statistic
        if np.isfinite(r_obs):
            null = np.empty(n_permutations)
            for i in range(n_permutations):
                null[i] = stats.spearmanr(a, rng.permutation(s)).statistic
            # A NaN null is not "at least as extreme" as the observed value, so
            # it never enters the exceedance count; only defined nulls do.
            p = (1 + np.sum(np.abs(null) >= abs(r_obs))) / (1 + n_permutations)
        else:
            # The correlation is undefined, so no permutation p-value exists.
            # Every exceedance comparison against NaN is False, so the formula
            # above would report its smallest possible value for an
            # association that was never measured.
            p = float("nan")
        rows.append(
            {
                "niche": niche,
                "spearman_r": r_obs,
                "p_value": p,
                "n_donors": len(s),
            }
        )
    return pd.DataFrame(rows).set_index("niche").sort_index()
