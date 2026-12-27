"""Generate the pre-registered progression-curves figure (issue #12).

Renders one panel per aligned niche: the measured donor abundance fractions
(27 donors) against the donor pseudo-progression score, overlaid with the
fitted pre-registered donor-level GAM smooth evaluated at cohort-mean
covariates and its pointwise Wald 95% band. Dashed vertical lines mark the
Q25/Q75 contrast scores reported in RESULTS.md Table 4.

Integrity contract (same pattern as the Figure 2a script):

* The script refits the pre-registered donor-level GAM from the committed
  abundance matrix (``niche_abundance_by_donor.csv``) and covariate table
  (``donor_covariates.csv``) with the public ``fit_niche_progression_gam``
  and requires agreement with the committed Table 4
  (``niche_progression_results.csv``) within ``REFIT_TOLERANCE`` -- a
  documented allowance for last-ULP BLAS drift across linear-algebra
  builds. Any larger divergence refuses to write.
* The figure and its source table
  (``reports/paper1_analysis/figure2b_progression_curves.csv``) are
  rendered from the committed CSVs, never from hand-edited numbers, so the
  committed SVG regenerates byte-identically; the test suite asserts that
  parity.

The figure is pure stdlib SVG generation: no plotting library, no fonts
loaded, no timestamps. All rendered values trace to committed measured
artifacts; nothing is simulated, estimated, or hand-edited.

Usage
-----
    python figures/make_progression_curves_figure.py            # write
    python figures/make_progression_curves_figure.py --check    # verify
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from seaad_niches.niche_progression import (  # noqa: E402
    fitted_progression_curves,
    fit_niche_progression_gam,
)

ANALYSIS_DIR = REPO_ROOT / "reports" / "paper1_analysis"
DEFAULT_ABUNDANCE = ANALYSIS_DIR / "niche_abundance_by_donor.csv"
DEFAULT_COVARIATES = REPO_ROOT / "reports" / "paper1_freeze" / "donor_covariates.csv"
DEFAULT_RESULTS = ANALYSIS_DIR / "niche_progression_results.csv"
DEFAULT_CURVE_CSV = ANALYSIS_DIR / "figure2b_progression_curves.csv"
DEFAULT_OUT = REPO_ROOT / "docs" / "figures" / "niche_progression_curves.svg"

# Pre-registered significance criterion (docs/ANALYSIS_PLAN.md): a niche is a
# confirmed result only when its donor-shuffle BH q-value is below 0.05.
FDR_ALPHA = 0.05

# Absolute agreement required between the refit and the committed Table 4 /
# curve CSV. The committed artifacts were measured in this environment;
# cross-build BLAS drift was measured at ~4e-11 on the fitted quantities, so
# 1e-9 is a documented last-ULP allowance, never a claim edit.
REFIT_TOLERANCE = 1e-9

# Deterministic curve grid: 51 evenly spaced scores across the observed
# donor range plus the two committed Table 4 contrast scores (Q25/Q75), so
# the CSV records the fitted values the contrast is computed from.
GRID_POINTS = 51

# Fixed canvas geometry (pixels). All layout is explicit so the output is
# byte-stable across platforms.
PANEL_WIDTH = 200
PANEL_HEIGHT = 150
GAP_X = 26
GAP_Y = 78
LEFT_MARGIN = 46
RIGHT_MARGIN = 20
TOP_MARGIN = 128
BOTTOM_MARGIN = 66
PANELS_PER_ROW = 4

_FONT = "font-family='DejaVu Sans, Helvetica, Arial, sans-serif'"
_STROKE = "#1a1a1a"


@dataclass(frozen=True)
class NicheResult:
    """The Table 4 inference fields one panel annotates.

    Attributes:
        niche: Aligned niche identifier (e.g. ``niche_0``).
        effect_size: Fitted abundance contrast (Q75 - Q25 score).
        std_error: Standard error of the contrast.
        ci95_low: Lower Wald 95% confidence bound of the contrast.
        ci95_high: Upper Wald 95% confidence bound of the contrast.
        donor_shuffle_p: Donor-shuffle permutation p-value.
        donor_shuffle_bh_q: Benjamini-Hochberg q-value across niches.
        n_donors: Number of donors in the fit.
        contrast_low_score: Q25 score of the pre-registered contrast.
        contrast_high_score: Q75 score of the pre-registered contrast.
    """

    niche: str
    effect_size: float
    std_error: float
    ci95_low: float
    ci95_high: float
    donor_shuffle_p: float
    donor_shuffle_bh_q: float
    n_donors: int
    contrast_low_score: float
    contrast_high_score: float


@dataclass(frozen=True)
class CurveRow:
    """One row of the committed curve table.

    Attributes:
        niche: Aligned niche identifier.
        score: Pseudo-progression score of the grid point.
        fitted: Fitted abundance at cohort-mean covariates.
        std_error: Pointwise standard error of the fitted value.
        ci95_low: Lower pointwise Wald 95% bound.
        ci95_high: Upper pointwise Wald 95% bound.
    """

    niche: str
    score: float
    fitted: float
    std_error: float
    ci95_low: float
    ci95_high: float


def _finite(value: float) -> bool:
    """Return True when ``value`` is a finite float."""
    return math.isfinite(value)


def load_results(csv_path: Path) -> list[NicheResult]:
    """Load the committed Table 4 results, failing closed on malformed rows.

    Args:
        csv_path: Path to ``niche_progression_results.csv``.

    Returns:
        Rows in file order (the pre-registered niche order).

    Raises:
        ValueError: If a required column is missing, non-finite, or
            internally inconsistent.
    """
    rows: list[NicheResult] = []
    with open(csv_path, newline="", encoding="utf-8") as handle:
        for record in csv.DictReader(handle):
            try:
                row = NicheResult(
                    niche=record["niche"],
                    effect_size=float(record["effect_size"]),
                    std_error=float(record["std_error"]),
                    ci95_low=float(record["ci95_low"]),
                    ci95_high=float(record["ci95_high"]),
                    donor_shuffle_p=float(record["donor_shuffle_p"]),
                    donor_shuffle_bh_q=float(record["donor_shuffle_bh_q"]),
                    n_donors=int(record["n_donors"]),
                    contrast_low_score=float(record["contrast_low_score"]),
                    contrast_high_score=float(record["contrast_high_score"]),
                )
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError(f"malformed results row {record!r}") from exc
            values = (
                row.effect_size,
                row.std_error,
                row.ci95_low,
                row.ci95_high,
                row.donor_shuffle_p,
                row.donor_shuffle_bh_q,
                row.contrast_low_score,
                row.contrast_high_score,
            )
            if not all(_finite(v) for v in values):
                raise ValueError(f"non-finite value in results row {record!r}")
            if not row.ci95_low <= row.effect_size <= row.ci95_high:
                raise ValueError(f"effect outside its CI in row {record!r}")
            if not 0.0 <= row.donor_shuffle_p <= 1.0:
                raise ValueError(f"p-value outside [0, 1] in row {record!r}")
            if not 0.0 <= row.donor_shuffle_bh_q <= 1.0:
                raise ValueError(f"q-value outside [0, 1] in row {record!r}")
            if not row.contrast_low_score < row.contrast_high_score:
                raise ValueError(f"inverted contrast scores in row {record!r}")
            rows.append(row)
    if not rows:
        raise ValueError("results table is empty")
    return rows


def load_curve_rows(csv_path: Path) -> list[CurveRow]:
    """Load the committed curve table, failing closed on malformed rows.

    Args:
        csv_path: Path to ``figure2b_progression_curves.csv``.

    Returns:
        Rows in file order.

    Raises:
        ValueError: If a required column is missing, non-finite, or
            internally inconsistent.
    """
    rows: list[CurveRow] = []
    with open(csv_path, newline="", encoding="utf-8") as handle:
        for record in csv.DictReader(handle):
            try:
                row = CurveRow(
                    niche=record["niche"],
                    score=float(record["score"]),
                    fitted=float(record["fitted"]),
                    std_error=float(record["std_error"]),
                    ci95_low=float(record["ci95_low"]),
                    ci95_high=float(record["ci95_high"]),
                )
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError(f"malformed curve row {record!r}") from exc
            if not all(
                _finite(v)
                for v in (
                    row.score,
                    row.fitted,
                    row.std_error,
                    row.ci95_low,
                    row.ci95_high,
                )
            ):
                raise ValueError(f"non-finite value in curve row {record!r}")
            if not row.ci95_low <= row.fitted <= row.ci95_high:
                raise ValueError(f"fitted value outside its CI in row {record!r}")
            if row.std_error < 0.0:
                raise ValueError(f"negative standard error in row {record!r}")
            rows.append(row)
    if not rows:
        raise ValueError("curve table is empty")
    return rows


def load_donor_inputs(
    abundance_path: Path, covariates_path: Path
) -> tuple[pd.DataFrame, pd.Series, pd.DataFrame]:
    """Load the committed donor-level GAM inputs, failing closed.

    Args:
        abundance_path: Path to ``niche_abundance_by_donor.csv``.
        covariates_path: Path to ``donor_covariates.csv``.

    Returns:
        The abundance matrix, pseudo-progression scores, and covariate
        table, aligned to the abundance donors in file order.

    Raises:
        ValueError: If donors, values, or required columns are invalid.
    """
    abundance = pd.read_csv(abundance_path, index_col=0)
    if abundance.index.has_duplicates:
        raise ValueError("abundance donors must be unique")
    if abundance.empty or abundance.shape[1] == 0:
        raise ValueError("abundance must contain donors and niches")
    abundance = abundance.astype(float)
    if not np.isfinite(abundance.to_numpy()).all():
        raise ValueError("abundance values must be finite")
    if (abundance.to_numpy() < 0).any():
        raise ValueError("abundance values must be non-negative fractions")
    row_sums = abundance.sum(axis=1).to_numpy()
    if not np.all(np.abs(row_sums - 1.0) <= 1e-6):
        raise ValueError("abundance rows must sum to 1 within 1e-6")

    table = pd.read_csv(covariates_path)
    if "included" not in table.columns:
        raise ValueError("covariate table must carry an 'included' column")
    table = table[table["included"]]
    for column in ("donor_id", "age", "sex", "pmi", "pseudo_progression_score"):
        if column not in table.columns:
            raise ValueError(f"covariate table missing column {column!r}")
    if table["donor_id"].duplicated().any():
        raise ValueError("covariate donors must be unique")
    if set(table["donor_id"]) != set(abundance.index):
        raise ValueError("covariate donors must equal the abundance donors")
    table = table.set_index("donor_id").loc[abundance.index]
    scores = table["pseudo_progression_score"].astype(float)
    if not np.isfinite(scores.to_numpy()).all():
        raise ValueError("pseudo-progression scores must be finite")
    covariates = table[["age", "sex", "pmi"]]
    return abundance, scores, covariates


def refit_table4(
    abundance: pd.DataFrame, scores: pd.Series, covariates: pd.DataFrame
) -> pd.DataFrame:
    """Refit the pre-registered GAM on the committed donor-level inputs.

    Args:
        abundance: Donor-by-niche abundance fractions.
        scores: Pseudo-progression score per donor.
        covariates: Donor covariates (age, sex, pmi).

    Returns:
        The refit Table 4 frame, one row per niche.
    """
    return fit_niche_progression_gam(abundance, scores, covariates)


def verify_refit(refit: pd.DataFrame, rows: list[NicheResult]) -> None:
    """Require the refit to agree with the committed Table 4.

    Args:
        refit: Output of :func:`refit_table4`.
        rows: Committed Table 4 rows.

    Raises:
        ValueError: If any fitted quantity or contrast score diverges by
            more than ``REFIT_TOLERANCE``.
    """
    if list(refit.index) != [row.niche for row in rows]:
        raise ValueError("refit niches do not match the committed Table 4")
    fields = ("effect_size", "std_error", "ci95_low", "ci95_high")
    committed = {
        field: np.array([getattr(row, field) for row in rows]) for field in fields
    }
    for field in fields:
        diff = np.abs(refit[field].to_numpy(dtype=float) - committed[field])
        if not (diff <= REFIT_TOLERANCE).all():
            raise ValueError(
                f"refit {field} diverges from the committed Table 4 "
                f"(max diff {diff.max():.3e} > {REFIT_TOLERANCE:.0e})"
            )
    for column in ("contrast_low_score", "contrast_high_score"):
        diff = np.abs(
            refit[column].to_numpy(dtype=float)
            - np.array([getattr(row, column) for row in rows])
        )
        if not (diff <= REFIT_TOLERANCE).all():
            raise ValueError(
                f"refit {column} diverges from the committed Table 4 "
                f"(max diff {diff.max():.3e} > {REFIT_TOLERANCE:.0e})"
            )


def curve_grid(scores: pd.Series, rows: list[NicheResult]) -> np.ndarray:
    """Build the deterministic evaluation grid.

    Args:
        scores: Observed donor pseudo-progression scores.
        rows: Committed Table 4 rows (for the contrast boundary scores).

    Returns:
        The sorted unique grid: 51 evenly spaced scores across the
        observed range plus the committed Q25/Q75 contrast scores.
    """
    base = np.linspace(
        float(scores.min()), float(scores.max()), GRID_POINTS
    )
    contrast = {rows[0].contrast_low_score, rows[0].contrast_high_score}
    return np.sort(np.unique(np.concatenate([base, sorted(contrast)])))


def compute_curve_rows(
    abundance: pd.DataFrame,
    scores: pd.Series,
    covariates: pd.DataFrame,
    grid: np.ndarray,
) -> list[CurveRow]:
    """Evaluate the fitted curves on the grid via the committed model code.

    Args:
        abundance: Donor-by-niche abundance fractions.
        scores: Pseudo-progression score per donor.
        covariates: Donor covariates (age, sex, pmi).
        grid: Scores at which to evaluate.

    Returns:
        Curve rows in (niche, grid) order.
    """
    frame = fitted_progression_curves(abundance, scores, covariates, grid)
    return [
        CurveRow(
            niche=str(record.niche),
            score=float(record.score),
            fitted=float(record.fitted),
            std_error=float(record.std_error),
            ci95_low=float(record.ci95_low),
            ci95_high=float(record.ci95_high),
        )
        for record in frame.itertuples()
    ]


def verify_curve_recompute(committed: list[CurveRow], refit: list[CurveRow]) -> None:
    """Require a fresh curve evaluation to agree with the committed table.

    Args:
        committed: Rows of the committed curve CSV.
        refit: Freshly recomputed rows on the same grid.

    Raises:
        ValueError: If shape, keys, or any value diverges by more than
            ``REFIT_TOLERANCE``.
    """
    if len(committed) != len(refit):
        raise ValueError(
            f"curve row count changed: {len(committed)} != {len(refit)}"
        )
    for want, got in zip(committed, refit, strict=True):
        if want.niche != got.niche:
            raise ValueError("curve niche order changed")
        for field in ("score", "fitted", "std_error", "ci95_low", "ci95_high"):
            diff = abs(getattr(want, field) - getattr(got, field))
            if diff > REFIT_TOLERANCE:
                raise ValueError(
                    f"recomputed curve {field} diverges for {want.niche} "
                    f"(diff {diff:.3e} > {REFIT_TOLERANCE:.0e})"
                )


def _fmt(value: float, digits: int = 2) -> str:
    """Format a coordinate deterministically (fixed decimals, no locale)."""
    return f"{value:.{digits}f}"


def _sig(value: float, digits: int = 10) -> str:
    """Format a recorded value at fixed significant digits (no locale)."""
    return f"{value:.{digits}g}"


def write_curve_csv(rows: list[CurveRow], csv_path: Path) -> None:
    """Write the curve table at the repo's 10-significant-digit recording.

    Args:
        rows: Curve rows in (niche, grid) order.
        csv_path: Destination CSV path.
    """
    lines = ["niche,score,fitted,std_error,ci95_low,ci95_high"]
    for row in rows:
        lines.append(
            ",".join(
                [
                    row.niche,
                    _sig(row.score),
                    _sig(row.fitted),
                    _sig(row.std_error),
                    _sig(row.ci95_low),
                    _sig(row.ci95_high),
                ]
            )
        )
    csv_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def render_svg(
    curves: list[CurveRow],
    results: list[NicheResult],
    abundance: pd.DataFrame,
    scores: pd.Series,
    curve_csv_path: Path,
    abundance_path: Path,
    results_path: Path,
) -> str:
    """Render the progression-curves figure as a deterministic SVG string.

    Args:
        curves: Committed curve rows (rendered, never recomputed here).
        results: Committed Table 4 rows (panel annotations and fill rule).
        abundance: Donor-by-niche abundance fractions (scatter points).
        scores: Donor pseudo-progression scores (scatter x positions).
        curve_csv_path: Curve CSV path (recorded, with SHA-256).
        abundance_path: Abundance CSV path (recorded, with SHA-256).
        results_path: Results CSV path (recorded, with SHA-256).

    Returns:
        The complete SVG document.
    """
    niches = [row.niche for row in results]
    by_niche: dict[str, list[CurveRow]] = {niche: [] for niche in niches}
    for row in curves:
        by_niche[row.niche].append(row)
    result_by_niche = {row.niche: row for row in results}

    n_donors = abundance.shape[0]
    x_min = float(scores.min())
    x_max = float(scores.max())
    x_pad = 0.03 * (x_max - x_min)
    x_min -= x_pad
    x_max += x_pad

    n_rows = math.ceil(len(niches) / PANELS_PER_ROW)
    width = (
        LEFT_MARGIN
        + PANELS_PER_ROW * PANEL_WIDTH
        + (PANELS_PER_ROW - 1) * GAP_X
        + RIGHT_MARGIN
    )
    height = TOP_MARGIN + n_rows * (PANEL_HEIGHT + GAP_Y) + BOTTOM_MARGIN
    n_confirmed = sum(1 for r in results if r.donor_shuffle_bh_q < FDR_ALPHA)

    def digest(path: Path) -> str:
        return hashlib.sha256(path.read_bytes()).hexdigest()

    parts: list[str] = [
        (f"<svg xmlns='http://www.w3.org/2000/svg' width='{width}' "
         f"height='{height}' viewBox='0 0 {width} {height}'>"),
        ("<!-- Generated by figures/make_progression_curves_figure.py "
         "(issue #12). Do not edit by hand. -->"),
        f"<!-- source: {curve_csv_path.relative_to(REPO_ROOT)} "
        f"sha256={digest(curve_csv_path)} -->",
        f"<!-- source: {abundance_path.relative_to(REPO_ROOT)} "
        f"sha256={digest(abundance_path)} -->",
        f"<!-- source: {results_path.relative_to(REPO_ROOT)} "
        f"sha256={digest(results_path)} -->",
        "<rect x='0' y='0' width='100%' height='100%' fill='white'/>",
        (f"<text x='{LEFT_MARGIN}' y='30' font-size='17' font-weight='bold' "
         f"{_FONT}>Niche&#8211;progression curves (Paper 1, donor-level "
         "GAM)</text>"),
        (f"<text x='{LEFT_MARGIN}' y='52' font-size='12' fill='#444' {_FONT}>"
         "Fitted abundance vs. donor pseudo-progression score at cohort-mean "
         f"covariates; shaded pointwise Wald 95% band; {n_donors} donors"
         "</text>"),
        (f"<text x='{LEFT_MARGIN}' y='70' font-size='12' fill='#444' {_FONT}>"
         "Dashed lines: Q25/Q75 contrast scores of Table 4. Filled markers: "
         f"niche passes the pre-registered donor-shuffle BH q &lt; {FDR_ALPHA} "
         f"({n_confirmed} of {len(results)} niches)</text>"),
        (f"<text x='{LEFT_MARGIN}' y='88' font-size='12' fill='#444' {_FONT}>"
         "Associations only; no causal claim. Annotated p/q: donor-shuffle "
         "permutation p-value and BH q-value from Table 4.</text>"),
    ]

    for index, niche in enumerate(niches):
        result = result_by_niche[niche]
        rows = by_niche[niche]
        col = index % PANELS_PER_ROW
        row_index = index // PANELS_PER_ROW
        ox = LEFT_MARGIN + col * (PANEL_WIDTH + GAP_X)
        oy = TOP_MARGIN + row_index * (PANEL_HEIGHT + GAP_Y)

        observed = abundance[niche].to_numpy(dtype=float)
        y_lo = min(min(r.ci95_low for r in rows), float(observed.min()))
        y_hi = max(max(r.ci95_high for r in rows), float(observed.max()))
        y_pad = 0.08 * (y_hi - y_lo) if y_hi > y_lo else 0.01
        y_lo -= y_pad
        y_hi += y_pad

        def xpix(value: float) -> float:
            return ox + (value - x_min) / (x_max - x_min) * PANEL_WIDTH

        def ypix(value: float) -> float:
            return oy + PANEL_HEIGHT - (value - y_lo) / (y_hi - y_lo) * PANEL_HEIGHT

        confirmed = result.donor_shuffle_bh_q < FDR_ALPHA
        fill = _STROKE if confirmed else "white"

        ribbon_points = [
            f"{_fmt(xpix(r.score))},{_fmt(ypix(r.ci95_high))}" for r in rows
        ]
        ribbon_points += [
            f"{_fmt(xpix(r.score))},{_fmt(ypix(r.ci95_low))}"
            for r in reversed(rows)
        ]
        ribbon = "\n".join(ribbon_points)
        polyline = "\n".join(
            f"{_fmt(xpix(r.score))},{_fmt(ypix(r.fitted))}" for r in rows
        )

        parts += [
            (f"<text x='{ox}' y='{oy - 26}' font-size='13' font-weight='bold' "
             f"{_FONT}>{niche}</text>"),
            (f"<text x='{ox}' y='{oy - 10}' font-size='11' fill='#333' {_FONT}>"
             f"p = {result.donor_shuffle_p:.4f}, "
             f"q = {result.donor_shuffle_bh_q:.4f}</text>"),
            (f"<rect x='{ox}' y='{oy}' width='{PANEL_WIDTH}' "
             f"height='{PANEL_HEIGHT}' fill='none' stroke='#bbbbbb' "
             "stroke-width='1'/>"),
            ("<polygon points='\n" + ribbon + "\n' fill='#1a1a1a' "
             "fill-opacity='0.14' stroke='none'/>"),
            ("<polyline points='\n" + polyline + "\n' fill='none' "
             f"stroke='{_STROKE}' stroke-width='1.8'/>"),
        ]
        for contrast in (
            result.contrast_low_score,
            result.contrast_high_score,
        ):
            parts.append(
                f"<line x1='{_fmt(xpix(contrast))}' y1='{oy}' "
                f"x2='{_fmt(xpix(contrast))}' y2='{oy + PANEL_HEIGHT}' "
                "stroke='#888888' stroke-dasharray='4 4' stroke-width='1'/>"
            )
        for donor in abundance.index:
            parts.append(
                f"<circle cx='{_fmt(xpix(float(scores.loc[donor])))}' "
                f"cy='{_fmt(ypix(float(abundance.loc[donor, niche])))}' "
                f"r='3' fill='{fill}' stroke='{_STROKE}' stroke-width='1.2'/>"
            )
        # Axis ticks: observed score range (x) and panel abundance range (y).
        parts += [
            (f"<text x='{_fmt(xpix(float(scores.min())))}' "
             f"y='{oy + PANEL_HEIGHT + 16}' font-size='10' "
             f"text-anchor='middle' fill='#444' {_FONT}>"
             f"{float(scores.min()):.2f}</text>"),
            (f"<text x='{_fmt(xpix(float(scores.max())))}' "
             f"y='{oy + PANEL_HEIGHT + 16}' font-size='10' "
             f"text-anchor='middle' fill='#444' {_FONT}>"
             f"{float(scores.max()):.2f}</text>"),
            (f"<text x='{ox - 5}' y='{_fmt(ypix(y_hi - y_pad) + 3)}' "
             f"font-size='10' text-anchor='end' fill='#444' {_FONT}>"
             f"{y_hi - y_pad:.3f}</text>"),
            (f"<text x='{ox - 5}' y='{_fmt(ypix(y_lo + y_pad) + 3)}' "
             f"font-size='10' text-anchor='end' fill='#444' {_FONT}>"
             f"{y_lo + y_pad:.3f}</text>"),
        ]
        if row_index == n_rows - 1:
            parts.append(
                f"<text x='{ox + PANEL_WIDTH // 2}' "
                f"y='{oy + PANEL_HEIGHT + 34}' font-size='11' "
                f"text-anchor='middle' fill='#444' {_FONT}>"
                "pseudo-progression score</text>"
            )
    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def _load_all(
    abundance_path: Path, covariates_path: Path, results_path: Path
) -> tuple[pd.DataFrame, pd.Series, pd.DataFrame, list[NicheResult]]:
    """Load every committed input and verify the refit against Table 4.

    Args:
        abundance_path: Path to ``niche_abundance_by_donor.csv``.
        covariates_path: Path to ``donor_covariates.csv``.
        results_path: Path to ``niche_progression_results.csv``.

    Returns:
        The aligned abundance, scores, covariates, and committed Table 4
        rows.

    Raises:
        ValueError: On any malformed input or refit divergence.
    """
    abundance, scores, covariates = load_donor_inputs(
        abundance_path, covariates_path
    )
    results = load_results(results_path)
    verify_refit(refit_table4(abundance, scores, covariates), results)
    return abundance, scores, covariates, results


def main(argv: list[str] | None = None) -> int:
    """CLI entry point: write the artifacts or verify the committed copies.

    Args:
        argv: Optional argument list (defaults to ``sys.argv[1:]``).

    Returns:
        0 on success; 1 when verification fails or ``--check`` finds a
        stale artifact. Never writes when verification fails.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--abundance", type=Path, default=DEFAULT_ABUNDANCE,
                        help="committed donor-by-niche abundance CSV")
    parser.add_argument("--covariates", type=Path, default=DEFAULT_COVARIATES,
                        help="committed donor covariate CSV")
    parser.add_argument("--results", type=Path, default=DEFAULT_RESULTS,
                        help="committed Table 4 results CSV")
    parser.add_argument("--curve-csv", type=Path, default=DEFAULT_CURVE_CSV,
                        help="committed curve table CSV")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT,
                        help="SVG output path")
    parser.add_argument("--check", action="store_true",
                        help="verify committed artifacts; do not write")
    args = parser.parse_args(argv)

    try:
        abundance, scores, covariates, results = _load_all(
            args.abundance, args.covariates, args.results
        )
        grid = curve_grid(scores, results)
        recomputed = compute_curve_rows(abundance, scores, covariates, grid)
        if args.check:
            if not args.curve_csv.exists():
                print(f"missing curve table: {args.curve_csv}", file=sys.stderr)
                return 1
            if not args.out.exists():
                print(f"missing figure: {args.out}", file=sys.stderr)
                return 1
            committed = load_curve_rows(args.curve_csv)
            verify_curve_recompute(committed, recomputed)
        else:
            args.curve_csv.parent.mkdir(parents=True, exist_ok=True)
            write_curve_csv(recomputed, args.curve_csv)
            committed = load_curve_rows(args.curve_csv)
        svg = render_svg(
            committed, results, abundance, scores,
            args.curve_csv, args.abundance, args.results,
        )
        if args.check:
            if args.out.read_text(encoding="utf-8") != svg:
                print(
                    f"stale figure: {args.out} does not match regeneration "
                    f"from {args.curve_csv}",
                    file=sys.stderr,
                )
                return 1
            print(f"figure and curve table up to date: {args.out}")
            return 0
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(svg, encoding="utf-8")
        print(
            f"wrote {args.curve_csv} ({len(committed)} rows) and {args.out} "
            f"({len(results)} niches)"
        )
        return 0
    except ValueError as exc:
        print(f"refusing to write: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
