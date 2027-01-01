"""Tests for the Figure 1 niche-maps figure (issue #14).

The rendered per-cell SVG is a bulky artifact (~1.6 MB), so it is not
committed (same convention as ``niche_alignment_map.csv``); it is pinned
by the committed provenance sidecar ``docs/figures/niche_maps.provenance.json``.
The data-free tests pin that sidecar, the deterministic selection rule
against the committed covariate/section-QC tables, the fail-closed
loaders, the refuse-on-divergence abundance guard, and rendering
determinism on synthetic fixtures. Byte-identical regeneration from the
staged h5ad is verified out-of-suite by ``python
figures/make_niche_maps_figure.py --check`` (recorded in docs/RESULTS.md
Table 6) because it requires the ~500 MB staged dataset.
"""

from __future__ import annotations

import json
import re
import xml.dom.minidom
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from figures.make_niche_maps_figure import (
    DEFAULT_COVARIATES,
    DEFAULT_MANIFEST,
    DEFAULT_SECTION_QC,
    DEFAULT_SIDECAR,
    N_NICHES,
    NICHE_COLORS,
    QUANTILE_LABELS,
    load_donor_scores,
    recompute_guarded_labels,
    render_svg,
    select_representative_donors,
    select_representative_sections,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DOC = REPO_ROOT / "docs" / "RESULTS.md"
README = REPO_ROOT / "README.md"

_CAUSAL_PATTERNS = re.compile(
    r"\b(causes?|caused|causing|drives?|drove|driving|"
    r"leads?\s+to|led\s+to|results?\s+in|resulted\s+in|"
    r"produces?|produced|induces?|induced|triggers?|triggered)\b",
    re.IGNORECASE,
)

_HASH_RE = re.compile(r"^[0-9a-f]{64}$")


def _sidecar() -> dict:
    return json.loads(DEFAULT_SIDECAR.read_text(encoding="utf-8"))


def _synthetic_covariates(scores: dict[str, float]) -> pd.DataFrame:
    """Build an included-donor covariate frame like load_donor_scores output."""
    return pd.DataFrame(
        {"pseudo_progression_score": list(scores.values())},
        index=pd.Index(list(scores.keys()), name="donor_id"),
    )


def _synthetic_panel() -> dict:
    """Small synthetic panel with two niches and a duplicated point."""
    x = np.array([1.0, 2.0, 3.0, 1.0, 2.5, 3.5])
    y = np.array([1.0, 2.0, 1.0, 1.0, 2.5, 3.5])
    niche = np.array([0, 0, 1, 0, 1, 1])
    return {
        "donor": "D00.00.000",
        "score": 0.5,
        "label": "median",
        "section": "D00.00.000.Cx00.MTG.1",
        "n_cells": len(x),
        "x": x,
        "y": y,
        "niche": niche,
    }


def _provenance() -> dict:
    return {
        "h5ad_sha256": "0" * 64,
        "manifest_sha256": "1" * 64,
        "covariates_sha256": "2" * 64,
        "section_qc_sha256": "3" * 64,
        "abundance_sha256": "4" * 64,
        "abundance_max_abs_diff": 0.0,
        "alignment_reference": "REF.SECTION.1",
    }


# --- committed sidecar pins -------------------------------------------------


def test_sidecar_well_formed_and_hash_pinned():
    """The committed sidecar is well-formed and pins the artifact by hash."""
    sidecar = _sidecar()
    assert sidecar["figure"] == "docs/figures/niche_maps.svg"
    assert sidecar["generator"] == "figures/make_niche_maps_figure.py"
    assert sidecar["issue"] == 14
    assert sidecar["committed"] is False
    assert _HASH_RE.match(sidecar["figure_sha256"])
    assert sidecar["figure_bytes"] > 0
    manifest = json.loads(DEFAULT_MANIFEST.read_text())
    assert sidecar["source_h5ad_sha256"] == manifest["source_dataset"]["sha256"]
    assert _HASH_RE.match(sidecar["niche_abundance_sha256"])
    assert sidecar["abundance_guard_max_abs_diff"] < sidecar[
        "abundance_guard_tolerance"
    ]
    assert len(sidecar["selection"]) == len(QUANTILE_LABELS)
    assert "no statistical claim" in sidecar["claims"]
    assert not _CAUSAL_PATTERNS.search(sidecar["note"])


def test_sidecar_selection_matches_committed_tables():
    """The sidecar selection equals the deterministic rule on committed CSVs."""
    covariates = load_donor_scores(DEFAULT_COVARIATES)
    selected = select_representative_donors(covariates)
    sections = select_representative_sections(
        DEFAULT_SECTION_QC, [d["donor"] for d in selected]
    )
    sidecar = _sidecar()["selection"]
    assert [s["quantile"] for s in sidecar] == list(QUANTILE_LABELS)
    for entry, recorded in zip(selected, sidecar):
        section, n_cells = sections[entry["donor"]]
        assert recorded["donor"] == entry["donor"]
        assert recorded["pseudo_progression_score"] == pytest.approx(
            entry["score"], abs=1e-12
        )
        assert recorded["section"] == section
        assert recorded["n_cells"] == n_cells


def test_sidecar_consistent_with_results_doc():
    """docs/RESULTS.md records the same figure hash and selection donors."""
    text = RESULTS_DOC.read_text(encoding="utf-8")
    sidecar = _sidecar()
    assert sidecar["figure_sha256"] in text
    for recorded in sidecar["selection"]:
        assert recorded["donor"] in text


def test_results_doc_marks_figure_completed():
    """docs/RESULTS.md marks Figure 1 completed and names the machinery."""
    text = RESULTS_DOC.read_text(encoding="utf-8")
    assert "Figure 1 (completed, issue #14)" in text
    assert "make_niche_maps_figure.py" in text
    assert "niche_maps.provenance.json" in text


def test_readme_documents_run_instructions():
    """README records how to regenerate the figure (acceptance criterion 2)."""
    text = README.read_text(encoding="utf-8")
    assert "make_niche_maps_figure.py" in text


# --- selection rule ---------------------------------------------------------


def test_selection_deterministic_and_extremes_exact():
    """Selection is deterministic; min/max donors are the exact extremes."""
    scores = {f"D{i:02d}": float(i) / 10.0 for i in range(27)}
    covariates = _synthetic_covariates(scores)
    first = select_representative_donors(covariates)
    second = select_representative_donors(covariates)
    assert first == second
    assert first[0]["donor"] == "D00"
    assert first[0]["score"] == 0.0
    assert first[-1]["donor"] == "D26"
    assert first[-1]["score"] == 2.6
    assert len({d["donor"] for d in first}) == 5


def test_selection_tie_breaks_to_smallest_donor_id():
    """Equidistant donors resolve to the lexicographically smallest ID."""
    covariates = _synthetic_covariates({"D02": 0.4, "D01": 0.6, "D00": 0.0,
                                        "D03": 1.0})
    selected = select_representative_donors(covariates)
    # Median target is 0.5; D02 (0.4) and D01 (0.6) tie at distance 0.1.
    assert selected[2]["donor"] == "D01"


def test_section_selection_tie_breaks_to_smallest_section_id(tmp_path):
    """Equal cell counts resolve to the lexicographically smallest section."""
    qc = pd.DataFrame(
        {
            "section_id": ["b.sec", "a.sec", "c.sec"],
            "donor_id": ["D00", "D00", "D00"],
            "n_cells_passing_cell_qc": [10, 10, 5],
            "passes_qc": [True, True, True],
        }
    )
    path = tmp_path / "section_qc.csv"
    qc.to_csv(path, index=False)
    assert select_representative_sections(path, ["D00"]) == {"D00": ("a.sec", 10)}


# --- fail-closed loaders ----------------------------------------------------


def test_load_donor_scores_fail_closed(tmp_path):
    """Malformed covariate tables are refused, never repaired."""
    base = pd.DataFrame(
        {
            "donor_id": ["D00", "D01"],
            "pseudo_progression_score": [0.1, 0.9],
            "included": [True, True],
        }
    )
    missing_col = base.drop(columns=["included"])
    path = tmp_path / "missing.csv"
    missing_col.to_csv(path, index=False)
    with pytest.raises(ValueError, match="missing columns"):
        load_donor_scores(path)

    none_included = base.copy()
    none_included["included"] = False
    path = tmp_path / "none.csv"
    none_included.to_csv(path, index=False)
    with pytest.raises(ValueError, match="no included donors"):
        load_donor_scores(path)

    nonfinite = base.copy()
    nonfinite.loc[0, "pseudo_progression_score"] = np.inf
    path = tmp_path / "nonfinite.csv"
    nonfinite.to_csv(path, index=False)
    with pytest.raises(ValueError, match="non-finite"):
        load_donor_scores(path)

    duplicated = pd.concat([base, base.iloc[:1]], ignore_index=True)
    path = tmp_path / "dup.csv"
    duplicated.to_csv(path, index=False)
    with pytest.raises(ValueError, match="duplicate donor_id"):
        load_donor_scores(path)


def test_section_selection_fail_closed(tmp_path):
    """A donor with no QC-passing section is refused loudly."""
    qc = pd.DataFrame(
        {
            "section_id": ["s1"],
            "donor_id": ["D00"],
            "n_cells_passing_cell_qc": [10],
            "passes_qc": [False],
        }
    )
    path = tmp_path / "section_qc.csv"
    qc.to_csv(path, index=False)
    with pytest.raises(ValueError, match="no QC-passing section"):
        select_representative_sections(path, ["D00"])


# --- abundance guard --------------------------------------------------------


def _synthetic_cells(n_per_section: int = 60) -> pd.DataFrame:
    """Two synthetic sections with enough cells for the frozen pipeline."""
    rng = np.random.default_rng(7)
    frames = []
    for section in ("S1", "S2"):
        frames.append(
            pd.DataFrame(
                {
                    "donor": f"donor-{section}",
                    "section": section,
                    "x": rng.uniform(0, 100, n_per_section),
                    "y": rng.uniform(0, 100, n_per_section),
                    "cell_type": rng.choice(["A", "B", "C"], n_per_section),
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def test_abundance_guard_refuses_divergence(tmp_path):
    """The guard refuses to render when recomputation disagrees (negative
    control proving the guard is load-bearing)."""
    cells = _synthetic_cells()
    wrong = pd.DataFrame(
        {f"niche_{i}": [0.0, 0.0] for i in range(N_NICHES)},
        index=pd.Index(["donor-S1", "donor-S2"], name="donor_id"),
    )
    path = tmp_path / "abundance.csv"
    wrong.to_csv(path)
    with pytest.raises(RuntimeError, match="diverges from the committed"):
        recompute_guarded_labels(cells, path)


# --- rendering --------------------------------------------------------------


def test_render_deterministic_and_well_formed():
    """Rendering is byte-deterministic on identical inputs and parses."""
    panel = _synthetic_panel()
    from figures.make_niche_maps_figure import _panel_dots

    panel["_dots"] = _panel_dots(panel)
    first = render_svg([panel], _provenance())
    second = render_svg([panel], _provenance())
    assert first == second
    xml.dom.minidom.parseString(first)


def test_render_dedupes_coincident_same_niche_points():
    """Coincident quantized points of one niche draw once; different niches
    at the same pixel each draw."""
    from figures.make_niche_maps_figure import _panel_dots

    panel = _synthetic_panel()
    dots = {label: (qx, qy) for label, qx, qy in _panel_dots(panel)}
    # Niche 0 has three points, two exactly coincident -> two dots.
    assert len(dots[0][0]) == 2
    # Niche 1 has three distinct points.
    assert len(dots[1][0]) == 3
    svg = render_svg([dict(panel, _dots=_panel_dots(panel))], _provenance())
    assert svg.count("<path") == 2
    for color in (NICHE_COLORS[0], NICHE_COLORS[1]):
        assert color in svg


def test_render_has_no_causal_language():
    """The rendered figure text makes no causal or statistical claim."""
    panel = _synthetic_panel()
    from figures.make_niche_maps_figure import _panel_dots

    panel["_dots"] = _panel_dots(panel)
    svg = render_svg([panel], _provenance())
    assert not _CAUSAL_PATTERNS.search(svg)
    assert "no statistical claim" in svg
