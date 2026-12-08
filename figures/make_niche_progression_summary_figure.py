"""Generate the pre-registered niche-progression summary figure (issue #22).

Renders a deterministic forest plot of the measured Paper 1 niche-progression
results: one row per aligned niche showing the fitted donor-level GAM
abundance contrast (Q75 - Q25 pseudo-progression score) with its Wald 95%
confidence interval, annotated with the donor-shuffle permutation p-value and
the Benjamini-Hochberg q-value.

The figure is pure stdlib SVG generation: no plotting library, no fonts
loaded, no timestamps. Given the same committed results CSV it regenerates
the committed SVG byte-identically; the test suite asserts that parity.

This script only *renders* already-committed measured numbers. It never
computes, simulates, or estimates results.

Usage
-----
    python figures/make_niche_progression_summary_figure.py            # write
    python figures/make_niche_progression_summary_figure.py --check    # verify
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import sys
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CSV = REPO_ROOT / "reports" / "paper1_analysis" / "niche_progression_results.csv"
DEFAULT_OUT = REPO_ROOT / "docs" / "figures" / "niche_progression_summary.svg"

# Pre-registered significance criterion (docs/ANALYSIS_PLAN.md): a niche is a
# confirmed result only when its donor-shuffle BH q-value is below 0.05.
FDR_ALPHA = 0.05

# Fixed canvas geometry (pixels). All layout is explicit so the output is
# byte-stable across platforms.
SVG_WIDTH = 960
ROW_HEIGHT = 52
TOP_MARGIN = 96
BOTTOM_MARGIN = 84
LABEL_X = 24
PLOT_LEFT = 150
PLOT_RIGHT = 660
ANNOT_X = 690

_FONT = "font-family='DejaVu Sans, Helvetica, Arial, sans-serif'"


@dataclass(frozen=True)
class NicheResult:
    """One row of the committed niche-progression results table.

    Attributes:
        niche: Aligned niche identifier (e.g. ``niche_0``).
        effect_size: Fitted abundance contrast (Q75 - Q25 score).
        ci95_low: Lower Wald 95% confidence bound.
        ci95_high: Upper Wald 95% confidence bound.
        donor_shuffle_p: Donor-shuffle permutation p-value.
        donor_shuffle_bh_q: Benjamini-Hochberg q-value across niches.
        n_donors: Number of donors in the fit.
    """

    niche: str
    effect_size: float
    ci95_low: float
    ci95_high: float
    donor_shuffle_p: float
    donor_shuffle_bh_q: float
    n_donors: int


def load_results(csv_path: Path) -> list[NicheResult]:
    """Load the committed results table, failing closed on any malformed row.

    Args:
        csv_path: Path to ``niche_progression_results.csv``.

    Returns:
        Rows in file order (the pre-registered niche order).

    Raises:
        ValueError: If a required column is missing or non-finite.
    """
    rows: list[NicheResult] = []
    with open(csv_path, newline="", encoding="utf-8") as handle:
        for record in csv.DictReader(handle):
            try:
                row = NicheResult(
                    niche=record["niche"],
                    effect_size=float(record["effect_size"]),
                    ci95_low=float(record["ci95_low"]),
                    ci95_high=float(record["ci95_high"]),
                    donor_shuffle_p=float(record["donor_shuffle_p"]),
                    donor_shuffle_bh_q=float(record["donor_shuffle_bh_q"]),
                    n_donors=int(record["n_donors"]),
                )
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError(f"malformed results row {record!r}") from exc
            values = (
                row.effect_size,
                row.ci95_low,
                row.ci95_high,
                row.donor_shuffle_p,
                row.donor_shuffle_bh_q,
            )
            if not all(math.isfinite(v) for v in values):
                raise ValueError(f"non-finite value in results row {record!r}")
            if not row.ci95_low <= row.effect_size <= row.ci95_high:
                raise ValueError(f"effect outside its CI in row {record!r}")
            rows.append(row)
    if not rows:
        raise ValueError("results table is empty")
    return rows


def _x_scale(rows: list[NicheResult]) -> tuple[float, float]:
    """Return (x_min, x_max): a symmetric axis covering every CI with margin."""
    extent = max(max(abs(r.ci95_low), abs(r.ci95_high)) for r in rows)
    limit = extent * 1.08
    return -limit, limit


def _fmt(value: float, digits: int = 2) -> str:
    """Format a coordinate deterministically (fixed decimals, no locale)."""
    return f"{value:.{digits}f}"


def render_svg(rows: list[NicheResult], csv_path: Path) -> str:
    """Render the forest plot as a deterministic SVG string.

    Args:
        rows: Results rows in display order.
        csv_path: Source CSV path (recorded, with its SHA-256, in a comment).

    Returns:
        The complete SVG document.
    """
    x_min, x_max = _x_scale(rows)
    plot_width = PLOT_RIGHT - PLOT_LEFT

    def xpix(value: float) -> float:
        return PLOT_LEFT + (value - x_min) / (x_max - x_min) * plot_width

    height = TOP_MARGIN + ROW_HEIGHT * len(rows) + BOTTOM_MARGIN
    zero_x = xpix(0.0)
    digest = hashlib.sha256(csv_path.read_bytes()).hexdigest()
    n_confirmed = sum(1 for r in rows if r.donor_shuffle_bh_q < FDR_ALPHA)

    parts: list[str] = [
        (f"<svg xmlns='http://www.w3.org/2000/svg' width='{SVG_WIDTH}' "
        f"height='{height}' viewBox='0 0 {SVG_WIDTH} {height}'>"),
        ("<!-- Generated by figures/make_niche_progression_summary_figure.py "
        "(issue #22). Do not edit by hand. -->"),
        f"<!-- source: {csv_path.relative_to(REPO_ROOT)} sha256={digest} -->",
        "<rect x='0' y='0' width='100%' height='100%' fill='white'/>",
        (f"<text x='{LABEL_X}' y='30' font-size='17' font-weight='bold' {_FONT}>"
        "Niche&#8211;progression associations (Paper 1, donor-level GAM)</text>"),
        (f"<text x='{LABEL_X}' y='52' font-size='12' fill='#444' {_FONT}>"
        "Abundance contrast (fitted value at Q75 minus Q25 of the donor "
        "pseudo-progression score), Wald 95% CI; 27 donors</text>"),
        (f"<text x='{LABEL_X}' y='70' font-size='12' fill='#444' {_FONT}>"
        f"Filled marker: donor-shuffle BH q &lt; {FDR_ALPHA} "
        f"({n_confirmed} of {len(rows)} niches)</text>"),
        # Zero reference line.
        (f"<line x1='{_fmt(zero_x)}' y1='{TOP_MARGIN - 14}' x2='{_fmt(zero_x)}' "
        f"y2='{height - BOTTOM_MARGIN + 10}' stroke='#888' "
        "stroke-dasharray='5 4' stroke-width='1'/>"),
    ]

    for index, row in enumerate(rows):
        cy = TOP_MARGIN + index * ROW_HEIGHT + ROW_HEIGHT // 2
        confirmed = row.donor_shuffle_bh_q < FDR_ALPHA
        fill = "#1a1a1a" if confirmed else "white"
        parts += [
            (f"<text x='{LABEL_X}' y='{cy + 4}' font-size='13' {_FONT}>"
            f"{row.niche}</text>"),
            # CI whisker with end caps.
            (f"<line x1='{_fmt(xpix(row.ci95_low))}' y1='{cy}' "
            f"x2='{_fmt(xpix(row.ci95_high))}' y2='{cy}' stroke='#1a1a1a' "
            "stroke-width='1.6'/>"),
            (f"<line x1='{_fmt(xpix(row.ci95_low))}' y1='{cy - 5}' "
            f"x2='{_fmt(xpix(row.ci95_low))}' y2='{cy + 5}' "
            "stroke='#1a1a1a' stroke-width='1.6'/>"),
            (f"<line x1='{_fmt(xpix(row.ci95_high))}' y1='{cy - 5}' "
            f"x2='{_fmt(xpix(row.ci95_high))}' y2='{cy + 5}' "
            "stroke='#1a1a1a' stroke-width='1.6'/>"),
            # Point estimate.
            (f"<circle cx='{_fmt(xpix(row.effect_size))}' cy='{cy}' r='6' "
            f"fill='{fill}' stroke='#1a1a1a' stroke-width='1.8'/>"),
            # Inference annotation.
            (f"<text x='{ANNOT_X}' y='{cy + 4}' font-size='12' fill='#333' "
            f"{_FONT}>p = {row.donor_shuffle_p:.4f}, "
            f"q = {row.donor_shuffle_bh_q:.4f}</text>"),
        ]

    # Axis with deterministic ticks at -limit, 0, +limit (2 dp).
    axis_y = height - BOTTOM_MARGIN + 26
    tick_lo = round(x_min, 2)
    tick_hi = round(x_max, 2)
    parts += [
        (f"<line x1='{PLOT_LEFT}' y1='{axis_y - 16}' x2='{PLOT_RIGHT}' "
        f"y2='{axis_y - 16}' stroke='#1a1a1a' stroke-width='1'/>"),
    ]
    for tick in (tick_lo, 0.0, tick_hi):
        tx = _fmt(xpix(tick))
        parts += [
            (f"<line x1='{tx}' y1='{axis_y - 21}' x2='{tx}' y2='{axis_y - 11}' "
            "stroke='#1a1a1a' stroke-width='1'/>"),
            (f"<text x='{tx}' y='{axis_y + 4}' font-size='11' text-anchor='middle' "
            f"{_FONT}>{tick:.2f}</text>"),
        ]
    parts += [
        (f"<text x='{ANNOT_X}' y='{TOP_MARGIN - 22}' font-size='12' "
        f"font-weight='bold' {_FONT}>donor-shuffle inference</text>"),
        (f"<text x='{(PLOT_LEFT + PLOT_RIGHT) // 2}' y='{axis_y + 24}' "
        f"font-size='12' text-anchor='middle' {_FONT}>"
        "abundance contrast (fraction units)</text>"),
        "</svg>",
    ]
    return "\n".join(parts) + "\n"


def main(argv: list[str] | None = None) -> int:
    """CLI entry point: write the figure or verify the committed copy.

    Args:
        argv: Optional argument list (defaults to ``sys.argv[1:]``).

    Returns:
        0 on success; 1 when ``--check`` finds the committed figure stale.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--csv", type=Path, default=DEFAULT_CSV,
                        help="committed results CSV to render")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT,
                        help="SVG output path")
    parser.add_argument("--check", action="store_true",
                        help="verify --out matches regeneration; do not write")
    args = parser.parse_args(argv)

    rows = load_results(args.csv)
    svg = render_svg(rows, args.csv)
    if args.check:
        if not args.out.exists():
            print(f"missing figure: {args.out}", file=sys.stderr)
            return 1
        if args.out.read_text(encoding="utf-8") != svg:
            print(f"stale figure: {args.out} does not match regeneration "
                  f"from {args.csv}", file=sys.stderr)
            return 1
        print(f"figure up to date: {args.out}")
        return 0
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(svg, encoding="utf-8")
    print(f"wrote {args.out} ({len(rows)} niches)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
