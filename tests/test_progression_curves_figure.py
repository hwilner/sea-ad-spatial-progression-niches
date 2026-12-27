"""Tests for the progression-curves figure and manuscript outline.

Covers issue #12 (progression-curve figure and its source table,
reproducible from committed code and artifacts) and issue #13 (draft
manuscript outline stating series position, cross-paper reuse, and
correlational-design limits). The parity tests pin the committed SVG and
curve CSV to regeneration from the committed measured artifacts; the
check-mode tests are the negative controls proving staleness and input
divergence are detected rather than silently ignored.
"""

from __future__ import annotations

import re
import xml.dom.minidom
from pathlib import Path

import numpy as np
import pytest

from figures.make_progression_curves_figure import (
    DEFAULT_ABUNDANCE,
    DEFAULT_COVARIATES,
    DEFAULT_CURVE_CSV,
    DEFAULT_OUT,
    DEFAULT_RESULTS,
    FDR_ALPHA,
    GRID_POINTS,
    REFIT_TOLERANCE,
    compute_curve_rows,
    curve_grid,
    load_curve_rows,
    load_donor_inputs,
    load_results,
    main,
    refit_table4,
    render_svg,
    verify_refit,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DOC = REPO_ROOT / "docs" / "RESULTS.md"
OUTLINE_DOC = REPO_ROOT / "docs" / "MANUSCRIPT_OUTLINE.md"

# Causal-claim verbs that must never appear in the associational outline.
_CAUSAL_PATTERNS = re.compile(
    r"\b(causes?|caused|causing|drives?|drove|driving|"
    r"leads?\s+to|led\s+to|results?\s+in|resulted\s+in|"
    r"produces?|produced|induces?|induced|triggers?|triggered)\b",
    re.IGNORECASE,
)

_N_DONORS = 27
_N_NICHES = 8


def _inputs():
    """Return the committed donor-level inputs and Table 4 rows."""
    abundance, scores, covariates = load_donor_inputs(
        DEFAULT_ABUNDANCE, DEFAULT_COVARIATES
    )
    return abundance, scores, covariates, load_results(DEFAULT_RESULTS)


def _render_committed() -> str:
    """Render the figure exactly as the parity test requires it."""
    abundance, scores, _, results = _inputs()
    curves = load_curve_rows(DEFAULT_CURVE_CSV)
    return render_svg(
        curves,
        results,
        abundance,
        scores,
        DEFAULT_CURVE_CSV,
        DEFAULT_ABUNDANCE,
        DEFAULT_RESULTS,
    )


def test_committed_figure_regenerates_byte_identically():
    """The committed SVG equals fresh rendering from the committed CSVs."""
    assert DEFAULT_OUT.read_text(encoding="utf-8") == _render_committed()


def test_committed_curve_csv_recomputes_within_refit_tolerance():
    """A fresh curve evaluation agrees with the committed curve table."""
    abundance, scores, covariates, results = _inputs()
    grid = curve_grid(scores, results)
    recomputed = compute_curve_rows(abundance, scores, covariates, grid)
    committed = load_curve_rows(DEFAULT_CURVE_CSV)
    assert len(committed) == len(recomputed)
    for want, got in zip(committed, recomputed, strict=True):
        assert want.niche == got.niche
        for field in ("score", "fitted", "std_error", "ci95_low", "ci95_high"):
            diff = abs(getattr(want, field) - getattr(got, field))
            assert diff <= REFIT_TOLERANCE, f"{want.niche} {field} drift {diff}"


def test_refit_reproduces_committed_table4():
    """The committed-input refit reproduces Table 4 within the tolerance."""
    abundance, scores, covariates, results = _inputs()
    verify_refit(refit_table4(abundance, scores, covariates), results)


def test_curve_csv_is_well_formed():
    """The curve table has the expected shape, grid, and internal order."""
    rows = load_curve_rows(DEFAULT_CURVE_CSV)
    assert len(rows) == _N_NICHES * (GRID_POINTS + 2)
    by_niche: dict[str, list] = {}
    for row in rows:
        by_niche.setdefault(row.niche, []).append(row)
    assert sorted(by_niche) == [f"niche_{index}" for index in range(_N_NICHES)]
    for niche_rows in by_niche.values():
        scores_seen = [row.score for row in niche_rows]
        assert scores_seen == sorted(scores_seen)
        assert len(set(scores_seen)) == len(scores_seen)
        for row in niche_rows:
            assert row.ci95_low <= row.fitted <= row.ci95_high
            assert row.std_error >= 0.0


def test_curve_contrast_rows_reproduce_table4_effect_sizes():
    """Fitted(Q75) - Fitted(Q25) on the CSV matches Table 4 effect sizes."""
    rows = load_curve_rows(DEFAULT_CURVE_CSV)
    results = {row.niche: row for row in load_results(DEFAULT_RESULTS)}
    by_niche: dict[str, dict[float, float]] = {}
    for row in rows:
        by_niche.setdefault(row.niche, {})[row.score] = row.fitted
    for niche, result in results.items():
        fitted = by_niche[niche]
        assert result.contrast_low_score in fitted
        assert result.contrast_high_score in fitted
        contrast = (
            fitted[result.contrast_high_score] - fitted[result.contrast_low_score]
        )
        assert abs(contrast - result.effect_size) <= REFIT_TOLERANCE


def test_figure_renders_all_panels_points_and_annotations():
    """Every panel carries its niche label, p/q annotation, and 27 points."""
    svg = _render_committed()
    results = load_results(DEFAULT_RESULTS)
    assert svg.count("<circle") == _N_NICHES * _N_DONORS
    for row in results:
        assert row.niche in svg
        annotation = (
            f"p = {row.donor_shuffle_p:.4f}, "
            f"q = {row.donor_shuffle_bh_q:.4f}"
        )
        assert annotation in svg
    assert svg.count("<polyline") == _N_NICHES
    assert svg.count("<polygon") == _N_NICHES
    assert svg.count("stroke-dasharray") == 2 * _N_NICHES


def test_significance_fill_rule_matches_fdr_criterion():
    """Scatter fill is filled iff the panel niche passes BH q < FDR_ALPHA."""
    svg = _render_committed()
    results = load_results(DEFAULT_RESULTS)
    n_confirmed = sum(1 for r in results if r.donor_shuffle_bh_q < FDR_ALPHA)
    assert svg.count("fill='#1a1a1a' stroke='#1a1a1a'") == (
        n_confirmed * _N_DONORS
    )
    assert svg.count("fill='white' stroke='#1a1a1a'") == (
        (len(results) - n_confirmed) * _N_DONORS
    )
    assert f"({n_confirmed} of {len(results)} niches)" in svg
    assert "Associations only; no causal claim." in svg


def test_svg_is_well_formed_with_provenance():
    """The figure parses as XML and records source SHA-256 provenance."""
    svg = _render_committed()
    document = xml.dom.minidom.parseString(svg)
    assert document.documentElement.tagName == "svg"
    assert svg.count("sha256=") == 3  # curve, abundance, results sources


def test_check_mode_passes_on_committed_artifacts():
    """--check exits 0 on the committed curve table and figure."""
    assert main(["--check"]) == 0


def test_check_mode_detects_stale_figure(tmp_path):
    """Negative control: --check fails on a mutated or missing figure."""
    stale = tmp_path / "stale.svg"
    stale.write_text(_render_committed() + "<!-- edited -->\n", encoding="utf-8")
    assert main(["--check", "--out", str(stale)]) == 1
    assert main(["--check", "--out", str(tmp_path / "missing.svg")]) == 1


def test_check_mode_detects_stale_curve_csv(tmp_path):
    """Negative control: --check fails on a mutated curve table."""
    mutated = tmp_path / "curves.csv"
    text = DEFAULT_CURVE_CSV.read_text(encoding="utf-8")
    row = text.splitlines()[1]
    fields = row.split(",")
    fields[2] = f"{float(fields[2]) + 0.01:.10g}"  # fitted drift
    mutated.write_text(
        text.replace(row, ",".join(fields), 1), encoding="utf-8"
    )
    assert main(["--check", "--curve-csv", str(mutated)]) == 1


def test_write_mode_refuses_on_divergent_inputs(tmp_path):
    """A perturbed abundance matrix trips the refit guard; nothing is written."""
    abundance, _, _, _ = _inputs()
    perturbed = abundance.copy()
    column = perturbed.columns[0]
    perturbed.loc[perturbed.index[0], column] += 0.05
    abundance_path = tmp_path / "abundance.csv"
    perturbed.to_csv(abundance_path, index_label="donor_id")
    out_csv = tmp_path / "curves.csv"
    out_svg = tmp_path / "figure.svg"
    status = main(
        [
            "--abundance", str(abundance_path),
            "--curve-csv", str(out_csv),
            "--out", str(out_svg),
        ]
    )
    assert status == 1
    assert not out_csv.exists()
    assert not out_svg.exists()


def test_loaders_fail_closed_on_malformed_rows(tmp_path):
    """Malformed committed tables are rejected, never rendered."""
    bad_curve = tmp_path / "bad_curve.csv"
    bad_curve.write_text(
        DEFAULT_CURVE_CSV.read_text(encoding="utf-8").replace(
            ",0.1252862767,", ",0.9,", 1
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="outside its CI"):
        load_curve_rows(bad_curve)

    bad_results = tmp_path / "bad_results.csv"
    bad_results.write_text(
        DEFAULT_RESULTS.read_text(encoding="utf-8").replace(
            "-0.01526773837,0.01264678044",
            "-0.9,0.01264678044",
            1,
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="outside its CI"):
        load_results(bad_results)


def test_curve_evaluation_rejects_invalid_grid():
    """The src curve evaluator fails closed on an unusable grid."""
    from seaad_niches.niche_progression import fitted_progression_curves

    abundance, scores, covariates, _ = _inputs()
    with pytest.raises(ValueError, match="one-dimensional"):
        fitted_progression_curves(
            abundance, scores, covariates, np.zeros((2, 2))
        )
    with pytest.raises(ValueError, match="finite"):
        fitted_progression_curves(
            abundance, scores, covariates, np.array([0.2, np.nan])
        )


def test_results_doc_embeds_figure2b_with_caption():
    """docs/RESULTS.md links the committed figure in its Figure 2b caption."""
    text = RESULTS_DOC.read_text(encoding="utf-8")
    assert "figures/niche_progression_curves.svg" in text
    assert "Figure 2b" in text
    assert "figure2b_progression_curves.csv" in text


def test_outline_states_series_position_reuse_and_limits():
    """Issue #13 acceptance: series position, reuse, and design limits."""
    text = OUTLINE_DOC.read_text(encoding="utf-8")
    assert "Paper 1 of 4" in text
    assert "reuse" in text.lower()
    assert "correlational" in text.lower()
    assert "## Limitations" in text


def test_outline_avoids_causal_language():
    """The draft outline contains no causal-claim verbs."""
    text = OUTLINE_DOC.read_text(encoding="utf-8")
    matches = _CAUSAL_PATTERNS.findall(text)
    assert matches == [], f"causal language in outline: {matches}"


def test_render_is_deterministic_across_calls():
    """Two independent renders from the committed CSVs are byte-identical."""
    assert _render_committed() == _render_committed()
