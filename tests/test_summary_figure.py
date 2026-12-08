"""Tests for the niche-progression summary figure and docs summary.

Covers issue #22 (summary figure reproducible from committed code) and
issue #23 (docs summary, associational language only). The parity test pins
the committed SVG to byte-identical regeneration from the committed results
CSV; the check-mode test is the negative control proving staleness is
detected rather than silently ignored.
"""

from __future__ import annotations

import re
import xml.dom.minidom
from pathlib import Path

import pytest

from figures.make_niche_progression_summary_figure import (
    DEFAULT_CSV,
    DEFAULT_OUT,
    FDR_ALPHA,
    load_results,
    main,
    render_svg,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
SUMMARY_DOC = REPO_ROOT / "docs" / "NICHE_PROGRESSION_SUMMARY.md"
RESULTS_DOC = REPO_ROOT / "docs" / "RESULTS.md"

# Causal-claim verbs that must never appear in the associational summary.
# Negation-safe by construction: the summary is required to avoid these
# outright (its disclaimers use "no causal claim is licensed" phrasing).
_CAUSAL_PATTERNS = re.compile(
    r"\b(causes?|caused|causing|drives?|drove|driving|"
    r"leads?\s+to|led\s+to|results?\s+in|resulted\s+in|"
    r"produces?|produced|induces?|induced|triggers?|triggered)\b",
    re.IGNORECASE,
)


def test_committed_figure_regenerates_byte_identically():
    """The committed SVG equals fresh regeneration from the committed CSV."""
    regenerated = render_svg(load_results(DEFAULT_CSV), DEFAULT_CSV)
    assert DEFAULT_OUT.read_text(encoding="utf-8") == regenerated


def test_figure_values_match_results_csv():
    """Every rendered annotation is the CSV value, not a hand-edited number."""
    rows = load_results(DEFAULT_CSV)
    svg = render_svg(rows, DEFAULT_CSV)
    assert len(rows) == 8
    for row in rows:
        assert row.niche in svg
        annotation = (
            f"p = {row.donor_shuffle_p:.4f}, q = {row.donor_shuffle_bh_q:.4f}"
        )
        assert annotation in svg
    assert svg.count("<circle") == len(rows)


def test_significance_marker_rule_matches_fdr_criterion():
    """Marker fill is filled iff BH q < FDR_ALPHA; the CSV values decide."""
    rows = load_results(DEFAULT_CSV)
    svg = render_svg(rows, DEFAULT_CSV)
    n_confirmed = sum(1 for r in rows if r.donor_shuffle_bh_q < FDR_ALPHA)
    assert svg.count("fill='#1a1a1a' stroke='#1a1a1a'") == n_confirmed
    assert svg.count("fill='white' stroke='#1a1a1a'") == len(rows) - n_confirmed
    assert f"({n_confirmed} of {len(rows)} niches)" in svg


def test_svg_is_well_formed_with_fixed_canvas():
    """The figure parses as XML on the fixed, deterministic canvas."""
    svg = render_svg(load_results(DEFAULT_CSV), DEFAULT_CSV)
    document = xml.dom.minidom.parseString(svg)
    root = document.documentElement
    assert root.tagName == "svg"
    assert root.getAttribute("width") == "960"
    assert "sha256=" in svg  # source-CSV provenance comment


def test_check_mode_detects_stale_figure(tmp_path):
    """Negative control: --check fails on a mutated or missing figure."""
    assert main(["--check"]) == 0
    stale = tmp_path / "stale.svg"
    stale.write_text(
        render_svg(load_results(DEFAULT_CSV), DEFAULT_CSV) + "<!-- edited -->\n",
        encoding="utf-8",
    )
    assert main(["--check", "--out", str(stale)]) == 1
    assert main(["--check", "--out", str(tmp_path / "missing.svg")]) == 1


def test_load_results_fails_closed_on_malformed_rows(tmp_path):
    """A results row whose effect sits outside its CI is rejected."""
    bad = tmp_path / "bad.csv"
    bad.write_text(
        DEFAULT_CSV.read_text(encoding="utf-8").replace(
            "-0.01526773837,0.01264678044,-0.04005497255",
            "-0.9,0.01264678044,-0.04005497255",
            1,
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="effect outside its CI"):
        load_results(bad)


def test_summary_doc_avoids_causal_language():
    """Issue #23 acceptance: the docs summary contains no causal language."""
    text = SUMMARY_DOC.read_text(encoding="utf-8")
    matches = _CAUSAL_PATTERNS.findall(text)
    assert matches == [], f"causal language in summary: {matches}"


def test_summary_doc_numbers_match_results_table():
    """Headline numbers in the summary are the measured Table 4 values."""
    text = SUMMARY_DOC.read_text(encoding="utf-8")
    rows = {r.niche: r for r in load_results(DEFAULT_CSV)}
    niche6 = rows["niche_6"]
    # Strongest association reported with its measured values.
    assert f"{niche6.effect_size:+.4f}" in text  # +0.0303
    assert "0.0445" in text  # nominal OLS p-value
    assert f"{niche6.donor_shuffle_p:.4f}" in text  # 0.0584
    assert "q < 0.05" in text  # pre-registered criterion
    assert "0.467" in text  # smallest BH q across niches
    assert "27 donors" in text and "69 sections" in text
    assert "1,887,728" in text  # QC-passing cells
    # Both null families and the deferral are described.
    assert "Donor-shuffle null (completed)" in text
    assert "deferred" in text.lower()
    # The figure is embedded from the committed path.
    assert "figures/niche_progression_summary.svg" in text
    # Headline: no confirmed association.
    assert "No niche abundance shows a progression association" in text


def test_results_doc_embeds_figure_with_caption():
    """docs/RESULTS.md links the committed figure in its Figure 2a caption."""
    text = RESULTS_DOC.read_text(encoding="utf-8")
    assert "figures/niche_progression_summary.svg" in text
    assert "Figure 2a" in text
