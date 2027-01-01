"""Generate the pre-registered Figure 1 niche maps (issue #14).

Renders the planned per-donor niche maps along the pseudo-progression
continuum: one panel per representative donor (the donors nearest to the
minimum, Q25, median, Q75, and maximum of the cohort pseudo-progression
score), each showing the QC-passing cells of that donor's largest
QC-passing section, colored by the Amendment A1 aligned niche label.

Integrity contract
------------------
The per-cell niche labels are recomputed from the staged, manifest-verified
h5ad with the same frozen pipeline as the measured 2026-11-28 analysis
(``scripts/run_paper1_analysis.py``: k = 6 neighbor graph, 24-subclass
neighbor composition, k-means with 8 niches and seed 0, Amendment A1
alignment). Before anything is written, the recomputed donor-by-niche
abundance matrix is compared with the committed
``reports/paper1_analysis/niche_abundance_by_donor.csv``; the script
refuses to write unless they agree within 1e-9 (the documented last-ULP
BLAS-drift allowance, same convention as the Figure 2b refit guard).
The maps are descriptive: they carry no p-values and make no statistical
claim.

The figure is pure stdlib SVG generation: no plotting library, no fonts
loaded, no timestamps. Cell coordinates are rendered at 0.5-pixel
quantization (the display resolution); coincident quantized points of the
same niche are drawn once, exactly as any raster renderer would composite
them. Given the same staged h5ad, frozen manifest, and committed tables,
the script regenerates the same SVG byte-identically.

The rendered SVG is a bulky per-cell artifact (~1.6 MB for the five
representative sections), so — like the alignment map in
``reports/paper1_analysis/README.md`` — it is not committed. Instead the
generator writes a small committed sidecar,
``docs/figures/niche_maps.provenance.json``, carrying the figure's
SHA-256 and byte length, every source digest, the abundance-guard
deviation, and the full selection record. ``--check`` regenerates the
figure and verifies it against the committed sidecar (and against a
locally present SVG), so the artifact is pinned by hash without being
committed.

Usage
-----
    python scripts/download_seaad.py --cache-dir data/seaad   # stage data
    python figures/make_niche_maps_figure.py                  # write + sidecar
    python figures/make_niche_maps_figure.py --check          # verify
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CACHE_DIR = REPO_ROOT / "data" / "seaad"
DEFAULT_MANIFEST = REPO_ROOT / "data" / "manifest.json"
DEFAULT_COVARIATES = REPO_ROOT / "reports" / "paper1_freeze" / "donor_covariates.csv"
DEFAULT_SECTION_QC = REPO_ROOT / "reports" / "paper1_freeze" / "section_qc.csv"
DEFAULT_ABUNDANCE = (
    REPO_ROOT / "reports" / "paper1_analysis" / "niche_abundance_by_donor.csv"
)
DEFAULT_OUT = REPO_ROOT / "docs" / "figures" / "niche_maps.svg"
DEFAULT_SIDECAR = REPO_ROOT / "docs" / "figures" / "niche_maps.provenance.json"

# Frozen pipeline parameters (docs/ANALYSIS_PLAN.md incl. Amendment A1;
# identical to scripts/run_paper1_analysis.py).
K_NEIGHBORS = 6
N_NICHES = 8
KMEANS_SEED = 0
# Abundance-guard tolerance: documented last-ULP BLAS-drift allowance,
# matching the Figure 2b refit-verification guard.
ABUNDANCE_TOLERANCE = 1e-9

# Score quantile targets defining "representative donors/stages".
QUANTILE_TARGETS = (0.0, 0.25, 0.5, 0.75, 1.0)
QUANTILE_LABELS = ("minimum", "Q25", "median", "Q75", "maximum")

# Fixed niche palette (Tableau 10, first 8), one color per aligned niche.
NICHE_COLORS = (
    "#4E79A7",
    "#F28E2B",
    "#E15759",
    "#76B7B2",
    "#59A14F",
    "#EDC948",
    "#B07AA1",
    "#FF9DA7",
)

# Fixed canvas geometry (pixels). All layout is explicit so the output is
# byte-stable across platforms.
PANEL_WIDTH = 330
PANEL_HEIGHT = 400
PLOT_MARGIN = 10
TOP_MARGIN = 118
BOTTOM_MARGIN = 108
LEFT_MARGIN = 16

_FONT = "font-family='DejaVu Sans, Helvetica, Arial, sans-serif'"


def _sha256(path: Path) -> str:
    """Return the SHA-256 hex digest of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_donor_scores(covariates_path: Path) -> pd.DataFrame:
    """Load the committed donor covariate table (included donors only).

    Args:
        covariates_path: Path to ``donor_covariates.csv``.

    Returns:
        DataFrame indexed by donor ID with at least a
        ``pseudo_progression_score`` column, one row per included donor.

    Raises:
        ValueError: If required columns are missing, a score is
            non-finite, donor IDs are duplicated, or no donor is included.
    """
    table = pd.read_csv(covariates_path)
    required = {"donor_id", "pseudo_progression_score", "included"}
    missing = required - set(table.columns)
    if missing:
        raise ValueError(f"covariate table missing columns: {sorted(missing)}")
    table = table[table["included"]]
    if table.empty:
        raise ValueError("covariate table has no included donors")
    if table["donor_id"].duplicated().any():
        raise ValueError("duplicate donor_id in covariate table")
    scores = table["pseudo_progression_score"].to_numpy(dtype=float)
    if not np.isfinite(scores).all():
        raise ValueError("non-finite pseudo-progression score")
    return table.set_index("donor_id")


def select_representative_donors(covariates: pd.DataFrame) -> list[dict]:
    """Select the donors nearest to the five fixed score quantile targets.

    Targets are the minimum, Q25, median, Q75, and maximum of the included
    donors' pseudo-progression scores (linear-interpolation quantiles, the
    NumPy default). Each target takes the donor minimizing |score -
    target|; ties break to the lexicographically smallest donor ID, and
    every donor is used at most once (targets are processed in fixed
    order). The rule is deterministic and uses committed data only.

    Args:
        covariates: Output of :func:`load_donor_scores`.

    Returns:
        One dict per target, in target order, with keys ``donor``,
        ``score``, ``target``, and ``label``.
    """
    donor_ids = list(covariates.index)
    scores = covariates["pseudo_progression_score"].to_numpy(dtype=float)
    targets = np.quantile(scores, QUANTILE_TARGETS)
    selected: list[dict] = []
    used: set[str] = set()
    for target, label in zip(targets, QUANTILE_LABELS):
        order = sorted(
            range(len(donor_ids)),
            key=lambda i: (abs(scores[i] - target), donor_ids[i]),
        )
        for i in order:
            if donor_ids[i] not in used:
                used.add(donor_ids[i])
                selected.append(
                    {
                        "donor": donor_ids[i],
                        "score": float(scores[i]),
                        "target": float(target),
                        "label": label,
                    }
                )
                break
    return selected


def select_representative_sections(
    section_qc_path: Path, donor_ids: list[str]
) -> dict[str, tuple[str, int]]:
    """Select each donor's largest QC-passing section.

    Args:
        section_qc_path: Path to the committed ``section_qc.csv``.
        donor_ids: Donors to select sections for.

    Returns:
        Mapping of donor ID to ``(section_id, n_cells_passing_cell_qc)``.
        Ties in cell count break to the lexicographically smallest
        section ID.

    Raises:
        ValueError: If required columns are missing or a donor has no
            QC-passing section.
    """
    table = pd.read_csv(section_qc_path)
    required = {"section_id", "donor_id", "n_cells_passing_cell_qc", "passes_qc"}
    missing = required - set(table.columns)
    if missing:
        raise ValueError(f"section QC table missing columns: {sorted(missing)}")
    selected: dict[str, tuple[str, int]] = {}
    for donor in donor_ids:
        sub = table[(table["donor_id"] == donor) & (table["passes_qc"])]
        if sub.empty:
            raise ValueError(f"donor {donor} has no QC-passing section")
        sub = sub.sort_values(
            ["n_cells_passing_cell_qc", "section_id"],
            ascending=[False, True],
            kind="stable",
        )
        row = sub.iloc[0]
        selected[donor] = (str(row["section_id"]), int(row["n_cells_passing_cell_qc"]))
    return selected


def _load_frozen_cells(cache_dir: Path, manifest_path: Path) -> pd.DataFrame:
    """Load the staged, manifest-verified, QC-masked frozen cell table.

    Reuses ``scripts/run_paper1_analysis._load_frozen_cells`` so the figure
    reads exactly the same cell table as the measured analysis (h5ad size +
    SHA-256 verified against the frozen manifest, freeze QC mask applied,
    donor set and cell count verified against the manifest).
    """
    sys.path.insert(0, str(REPO_ROOT / "scripts"))
    import run_paper1_analysis as analysis

    manifest = json.loads(manifest_path.read_text())
    return analysis._load_frozen_cells(cache_dir, manifest)


def recompute_guarded_labels(
    cells: pd.DataFrame, abundance_path: Path
) -> tuple[dict, float]:
    """Re-run the frozen niche pipeline and guard against the committed table.

    Recomputes the donor-by-niche abundance matrix with the frozen
    parameters and requires agreement with the committed
    ``niche_abundance_by_donor.csv`` within :data:`ABUNDANCE_TOLERANCE`.

    Args:
        cells: Frozen QC-passing cell table from :func:`_load_frozen_cells`.
        abundance_path: Path to the committed abundance matrix.

    Returns:
        A tuple ``(details, max_abs_diff)`` where ``details`` is the
        aggregation details dict (including ``aligned_labels``) and
        ``max_abs_diff`` is the largest absolute deviation from the
        committed matrix.

    Raises:
        RuntimeError: If the recomputed abundance diverges from the
            committed matrix beyond the tolerance.
    """
    from seaad_niches.niche_abundance import aggregate_frozen_niche_abundance

    abundance, details = aggregate_frozen_niche_abundance(
        cells, k_neighbors=K_NEIGHBORS, n_niches=N_NICHES, seed=KMEANS_SEED
    )
    abundance = abundance.sort_index()
    committed = pd.read_csv(abundance_path)
    committed = committed.set_index("donor_id").sort_index()
    if list(abundance.index) != list(committed.index) or list(
        abundance.columns
    ) != list(committed.columns):
        raise RuntimeError("recomputed abundance shape/labels diverge from committed")
    max_abs_diff = float(
        np.abs(abundance.to_numpy() - committed.to_numpy()).max()
    )
    if not max_abs_diff < ABUNDANCE_TOLERANCE:
        raise RuntimeError(
            "recomputed abundance diverges from the committed matrix "
            f"(max abs diff {max_abs_diff:.3e} >= {ABUNDANCE_TOLERANCE:.0e}); "
            "refusing to render"
        )
    return details, max_abs_diff


def build_panels(
    cells: pd.DataFrame,
    details: dict,
    selected_donors: list[dict],
    selected_sections: dict[str, tuple[str, int]],
) -> list[dict]:
    """Assemble per-panel point clouds (x, y, aligned niche) for rendering.

    Args:
        cells: Frozen QC-passing cell table.
        details: Aggregation details from :func:`recompute_guarded_labels`.
        selected_donors: Output of :func:`select_representative_donors`.
        selected_sections: Output of :func:`select_representative_sections`.

    Returns:
        One dict per selected donor with keys ``donor``, ``score``,
        ``label``, ``section``, ``n_cells``, ``x``, ``y``, and ``niche``.

    Raises:
        RuntimeError: If a selected section's cell count disagrees with
            the committed section QC table.
    """
    cells = cells.reset_index(drop=True)
    section_arr = cells["section"].astype(str).to_numpy()
    aligned = np.asarray(details["aligned_labels"])
    panels: list[dict] = []
    for entry in selected_donors:
        donor = entry["donor"]
        section, n_cells = selected_sections[donor]
        idx = np.flatnonzero(section_arr == section)
        if len(idx) != n_cells:
            raise RuntimeError(
                f"section {section} has {len(idx)} staged cells, expected "
                f"{n_cells} from the committed section QC table"
            )
        panels.append(
            {
                "donor": donor,
                "score": entry["score"],
                "label": entry["label"],
                "section": section,
                "n_cells": n_cells,
                "x": cells["x"].to_numpy(dtype=float)[idx],
                "y": cells["y"].to_numpy(dtype=float)[idx],
                "niche": aligned[idx],
            }
        )
    return panels


def _quantize(points: np.ndarray) -> np.ndarray:
    """Round pixel coordinates to the 0.5-pixel display grid."""
    return np.rint(points * 2.0).astype(np.int64)


def _fmt_half(quantized: int) -> str:
    """Format an integer half-pixel value deterministically (exact halves)."""
    return f"{quantized / 2:.1f}"


def _panel_dots(panel: dict) -> list[tuple[int, np.ndarray, np.ndarray]]:
    """Map a panel's cells to quantized plot pixels, deduplicated per niche.

    Returns one ``(niche, qx, qy)`` tuple per present niche, in niche
    order, with the deduplicated quantized coordinates of that niche's
    points. Quantization to the 0.5-pixel display grid and deduplication
    of coincident same-niche points mirror what any raster renderer
    composites; no data value is altered.
    """
    x = panel["x"]
    y = panel["y"]
    niche = panel["niche"]
    x_min, x_max = float(x.min()), float(x.max())
    y_min, y_max = float(y.min()), float(y.max())
    span_x = max(x_max - x_min, 1e-9)
    span_y = max(y_max - y_min, 1e-9)
    # Plot area is the panel rect (PANEL_WIDTH - 4) x (PANEL_HEIGHT - 76)
    # with PLOT_MARGIN inside it on every side.
    box_w = PANEL_WIDTH - 4
    box_h = PANEL_HEIGHT - 76
    inner_w = box_w - 2 * PLOT_MARGIN
    inner_h = box_h - 2 * PLOT_MARGIN
    scale = min(inner_w / span_x, inner_h / span_y)
    cx = 0.5 * (x_min + x_max)
    cy = 0.5 * (y_min + y_max)
    px = 0.5 * box_w + (x - cx) * scale
    # SVG y grows downward; flip so tissue up is up.
    py = 0.5 * box_h - (y - cy) * scale
    qx = _quantize(px)
    qy = _quantize(py)
    out: list[tuple[int, np.ndarray, np.ndarray]] = []
    for label in range(N_NICHES):
        mask = niche == label
        if not mask.any():
            continue
        keys = qx[mask].astype(np.int64) * 1_000_003 + qy[mask].astype(np.int64)
        _, first = np.unique(keys, return_index=True)
        first.sort()
        out.append((label, qx[mask][first], qy[mask][first]))
    return out


def render_svg(panels: list[dict], provenance: dict) -> str:
    """Render the niche-map figure as a deterministic SVG string.

    Args:
        panels: Output of :func:`build_panels`.
        provenance: Provenance record embedded as SVG comments (source
            SHA-256 digests, the abundance-guard deviation, the selection
            record, and the alignment reference section).

    Returns:
        The complete SVG document.
    """
    width = LEFT_MARGIN * 2 + PANEL_WIDTH * len(panels)
    height = TOP_MARGIN + PANEL_HEIGHT + BOTTOM_MARGIN
    parts: list[str] = [
        (f"<svg xmlns='http://www.w3.org/2000/svg' width='{width}' "
         f"height='{height}' viewBox='0 0 {width} {height}'>"),
        ("<!-- Generated by figures/make_niche_maps_figure.py (issue #14). "
         "Do not edit by hand. -->"),
        f"<!-- source_h5ad_sha256: {provenance['h5ad_sha256']} -->",
        f"<!-- freeze_manifest_sha256: {provenance['manifest_sha256']} -->",
        f"<!-- donor_covariates_sha256: {provenance['covariates_sha256']} -->",
        f"<!-- section_qc_sha256: {provenance['section_qc_sha256']} -->",
        f"<!-- niche_abundance_sha256: {provenance['abundance_sha256']} -->",
        (f"<!-- abundance_guard_max_abs_diff: "
         f"{provenance['abundance_max_abs_diff']:.3e} "
         f"(tolerance {ABUNDANCE_TOLERANCE:.0e}) -->"),
        (f"<!-- alignment_reference_section: "
         f"{provenance['alignment_reference']} -->"),
        ("<!-- selection: "
         + "; ".join(
             f"{p['label']}={p['donor']} (score {p['score']:.10f}, "
             f"section {p['section']}, n={p['n_cells']})" for p in panels
         )
         + " -->"),
        "<rect x='0' y='0' width='100%' height='100%' fill='white'/>",
        (f"<text x='{LEFT_MARGIN}' y='30' font-size='17' font-weight='bold' "
         f"{_FONT}>Figure 1. Per-donor niche maps along the "
         "pseudo-progression continuum (descriptive)</text>"),
        (f"<text x='{LEFT_MARGIN}' y='52' font-size='12' fill='#444' {_FONT}>"
         "QC-passing cells of one representative section per donor; donors at "
         "the minimum / Q25 / median / Q75 / maximum of the cohort "
         "pseudo-progression score</text>"),
        (f"<text x='{LEFT_MARGIN}' y='70' font-size='12' fill='#444' {_FONT}>"
         "k = 6 neighbor graph, 24-subclass neighbor composition, k-means "
         "with 8 niches (seed 0), Amendment A1 cross-section alignment</text>"),
        (f"<text x='{LEFT_MARGIN}' y='88' font-size='12' fill='#444' {_FONT}>"
         "Aligned niche label per cell (color). These maps are descriptive "
         "and make no statistical claim.</text>"),
    ]

    for index, panel in enumerate(panels):
        ox = LEFT_MARGIN + index * PANEL_WIDTH
        oy = TOP_MARGIN
        section_short = panel["section"].split(".", 3)[-1]
        parts += [
            (f"<text x='{ox + PLOT_MARGIN}' y='{oy + 14}' font-size='13' "
             f"font-weight='bold' {_FONT}>{panel['label']}: donor "
             f"{panel['donor']}</text>"),
            (f"<text x='{ox + PLOT_MARGIN}' y='{oy + 32}' font-size='11' "
             f"fill='#444' {_FONT}>score {panel['score']:.4f} &#183; "
             f"{panel['n_cells']:,} cells</text>"),
            (f"<text x='{ox + PLOT_MARGIN}' y='{oy + 48}' font-size='10' "
             f"fill='#666' {_FONT}>section {section_short}</text>"),
            (f"<rect x='{ox}' y='{oy + 56}' width='{PANEL_WIDTH - 4}' "
             f"height='{PANEL_HEIGHT - 76}' fill='#fafafa' stroke='#bbb' "
             "stroke-width='1'/>"),
        ]
        dots = panel["_dots"]
        for niche_label, qx, qy in dots:
            segments = "".join(
                f"M{_fmt_half(int(a))} {_fmt_half(int(b))}h0"
                for a, b in zip(qx, qy)
            )
            # Shift path into the panel's plot rect via a group transform.
            parts.append(
                f"<g transform='translate({ox} {oy + 56})'>"
                f"<path d='{segments}' fill='none' "
                f"stroke='{NICHE_COLORS[niche_label]}' stroke-width='1.6' "
                "stroke-linecap='round'/></g>"
            )

    # Legend: one swatch per aligned niche.
    legend_y = TOP_MARGIN + PANEL_HEIGHT + 8
    parts.append(
        f"<text x='{LEFT_MARGIN}' y='{legend_y + 12}' font-size='12' "
        f"font-weight='bold' {_FONT}>aligned niche</text>"
    )
    for label in range(N_NICHES):
        lx = LEFT_MARGIN + 110 + label * 92
        parts += [
            (f"<rect x='{lx}' y='{legend_y}' width='12' height='12' "
             f"fill='{NICHE_COLORS[label]}'/>"),
            (f"<text x='{lx + 17}' y='{legend_y + 11}' font-size='11' "
             f"{_FONT}>niche_{label}</text>"),
        ]
    parts += [
        (f"<text x='{LEFT_MARGIN}' y='{legend_y + 34}' font-size='11' "
         f"fill='#666' {_FONT}>Points: QC-passing cells rendered at "
         "0.5-pixel display resolution; coincident points of the same niche "
         "are drawn once.</text>"),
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
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR,
                        help="staged dataset directory (MANIFEST.json + h5ad)")
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST,
                        help="frozen dataset manifest")
    parser.add_argument("--covariates", type=Path, default=DEFAULT_COVARIATES,
                        help="committed donor covariate table")
    parser.add_argument("--section-qc", type=Path, default=DEFAULT_SECTION_QC,
                        help="committed section QC table")
    parser.add_argument("--abundance", type=Path, default=DEFAULT_ABUNDANCE,
                        help="committed donor-by-niche abundance matrix")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT,
                        help="SVG output path")
    parser.add_argument("--sidecar", type=Path, default=DEFAULT_SIDECAR,
                        help="committed provenance sidecar path")
    parser.add_argument("--check", action="store_true",
                        help="verify the sidecar (and --out if present) "
                        "against regeneration; do not write")
    args = parser.parse_args(argv)

    covariates = load_donor_scores(args.covariates)
    selected_donors = select_representative_donors(covariates)
    selected_sections = select_representative_sections(
        args.section_qc, [d["donor"] for d in selected_donors]
    )

    cells = _load_frozen_cells(args.cache_dir, args.manifest)
    details, max_abs_diff = recompute_guarded_labels(cells, args.abundance)
    panels = build_panels(cells, details, selected_donors, selected_sections)
    for panel in panels:
        panel["_dots"] = _panel_dots(panel)

    manifest = json.loads(args.manifest.read_text())
    provenance = {
        "h5ad_sha256": manifest["source_dataset"]["sha256"],
        "manifest_sha256": _sha256(args.manifest),
        "covariates_sha256": _sha256(args.covariates),
        "section_qc_sha256": _sha256(args.section_qc),
        "abundance_sha256": _sha256(args.abundance),
        "abundance_max_abs_diff": max_abs_diff,
        "alignment_reference": details["reference"],
    }
    svg = render_svg(panels, provenance)
    sidecar = {
        "figure": "docs/figures/niche_maps.svg",
        "generator": "figures/make_niche_maps_figure.py",
        "issue": 14,
        "committed": False,
        "note": (
            "Bulky per-cell artifact; not committed (same convention as "
            "reports/paper1_analysis/niche_alignment_map.csv). Regenerate "
            "with `python figures/make_niche_maps_figure.py` after staging "
            "the h5ad; `--check` verifies the regeneration against this "
            "record."
        ),
        "figure_sha256": hashlib.sha256(svg.encode("utf-8")).hexdigest(),
        "figure_bytes": len(svg.encode("utf-8")),
        "source_h5ad_sha256": provenance["h5ad_sha256"],
        "freeze_manifest_sha256": provenance["manifest_sha256"],
        "donor_covariates_sha256": provenance["covariates_sha256"],
        "section_qc_sha256": provenance["section_qc_sha256"],
        "niche_abundance_sha256": provenance["abundance_sha256"],
        "abundance_guard_max_abs_diff": max_abs_diff,
        "abundance_guard_tolerance": ABUNDANCE_TOLERANCE,
        "alignment_reference_section": provenance["alignment_reference"],
        "selection": [
            {
                "quantile": p["label"],
                "donor": p["donor"],
                "pseudo_progression_score": p["score"],
                "section": p["section"],
                "n_cells": int(p["n_cells"]),
            }
            for p in panels
        ],
        "claims": "descriptive maps; no statistical claim",
    }
    sidecar_text = json.dumps(sidecar, indent=2) + "\n"
    if args.check:
        ok = True
        if not args.sidecar.exists():
            print(f"missing provenance sidecar: {args.sidecar}", file=sys.stderr)
            return 1
        if args.sidecar.read_text(encoding="utf-8") != sidecar_text:
            print(f"stale provenance sidecar: {args.sidecar} does not match "
                  "regeneration from the staged h5ad and committed tables",
                  file=sys.stderr)
            ok = False
        if args.out.exists() and args.out.read_text(encoding="utf-8") != svg:
            print(f"stale figure: {args.out} does not match regeneration",
                  file=sys.stderr)
            ok = False
        if ok:
            print(f"figure provenance up to date: {args.sidecar}")
            return 0
        return 1
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(svg, encoding="utf-8")
    args.sidecar.write_text(sidecar_text, encoding="utf-8")
    total = sum(int(p["n_cells"]) for p in panels)
    print(f"wrote {args.out} ({len(panels)} panels, {total:,} cells)")
    print(f"wrote {args.sidecar}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
