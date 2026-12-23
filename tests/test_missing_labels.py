"""Regression tests: a missing cell-type label must fail closed.

A pandas categorical encodes a missing value as the code ``-1``. NumPy reads
``-1`` as the last element when the codes index the one-hot matrix, so a
cell with no cell type was counted as the last subclass of the vocabulary.
The composition and enrichment matrices came out well formed and wrong, and
the pipeline path turned the missing value into the literal string ``"None"``,
which is a spurious entry in the fixed subclass vocabulary.

Every boundary that consumes a label column now rejects a missing label.
"""

import json

import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix

from seaad_niches import io
from seaad_niches.niche_abundance import section_niche_labels
from seaad_niches.spatial import neighbor_composition, neighborhood_enrichment


def _path_graph(n_cells: int = 3) -> csr_matrix:
    """Return a small symmetric path graph with ``n_cells`` nodes."""
    rows = np.arange(n_cells - 1)
    cols = rows + 1
    data = np.ones(2 * (n_cells - 1))
    return csr_matrix(
        (data, (np.r_[rows, cols], np.r_[cols, rows])), shape=(n_cells, n_cells)
    )


def test_neighbor_composition_rejects_missing_labels():
    """A missing cell type must not be counted as the last subclass."""
    labels = pd.Series(["Astro", "Micro", None])
    with pytest.raises(ValueError, match="missing values"):
        neighbor_composition(_path_graph(), labels)


def test_neighborhood_enrichment_rejects_missing_labels():
    """A missing cell type must not be counted as the last subclass."""
    labels = pd.Series(["Astro", "Micro", None])
    with pytest.raises(ValueError, match="missing values"):
        neighborhood_enrichment(_path_graph(), labels, n_permutations=5, seed=0)


def test_section_niche_labels_rejects_missing_cell_types():
    """A missing cell type must not become the literal string ``"None"``."""
    cells = pd.DataFrame(
        {
            "x": [0.0, 1.0, 2.0],
            "y": [0.0, 1.0, 2.0],
            "cell_type": ["Astro", "Micro", None],
        }
    )
    with pytest.raises(ValueError, match="missing values"):
        section_niche_labels(cells, vocabulary=["Astro", "Micro"], n_niches=2)


def test_load_merfish_cells_rejects_missing_cell_types(tmp_path, monkeypatch):
    """A missing cell-type annotation must not become a spurious cell type."""
    (tmp_path / "MANIFEST.json").write_text(json.dumps({"file": "mini.h5ad"}))
    obs = pd.DataFrame(
        {
            "donor": ["D1", "D1", "D1"],
            "section": ["S1", "S1", "S1"],
            "x": [0.0, 1.0, 2.0],
            "y": [0.0, 1.0, 2.0],
            "subclass": ["Astro", "Micro", None],
        },
        index=["c0", "c1", "c2"],
    )
    monkeypatch.setattr(io, "_read_obs", lambda path: (obs, None))
    with pytest.raises(ValueError, match="missing values"):
        io.load_merfish_cells(tmp_path)
