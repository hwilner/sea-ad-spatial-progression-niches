# SEA-AD Spatial Progression Niches

This independent research repository plans and tracks a spatial analysis of cell-type neighborhood remodeling along the Alzheimer's disease pseudo-progression continuum in the SEA-AD atlas. It provides analysis utilities plus a one-command pipeline over the **open** SEA-AD MTG MERFISH dataset (no DUA required).

## Introduction

Alzheimer's disease remodels not just cell-type abundances but the *spatial neighborhoods* cells live in. This project asks whether microanatomical niches in the middle temporal gyrus change systematically along the SEA-AD pseudo-progression continuum, using the open MERFISH atlas alone. See [docs/INTRODUCTION.md](docs/INTRODUCTION.md) for the full introduction.

## Extended introduction

A zero-background guide to the dataset, the spatial-niche concept, and the analysis strategy — written for readers new to spatial transcriptomics — is in [docs/EXTENDED_INTRODUCTION.md](docs/EXTENDED_INTRODUCTION.md).

## Materials and methods

Open SEA-AD MTG MERFISH cells (1,888,729 cells, 27 donors, 69 sections; scripted, checksummed download) → technical dataset freeze (1,887,728 QC-passing cells, all 27 donors and 69 sections retained) → per-section k-NN neighbor graphs → subclass neighborhood-enrichment z-scores against a label-permutation null → niche detection by clustering neighbor-composition vectors (Leiden if installed, deterministic k-means fallback) → donor-level niche-abundance vs. pseudo-progression association (pre-registered covariate-adjusted GAM + permutation nulls; associations only, no causal claims). Full scope, design decisions, and hygiene rules: [docs/METHODS.md](docs/METHODS.md); data access, provenance, and freeze criteria: [docs/DATA_ACCESS.md](docs/DATA_ACCESS.md), [docs/DATA_SOURCES.md](docs/DATA_SOURCES.md), [docs/DATASET_FREEZE.md](docs/DATASET_FREEZE.md).

## Results

Completed and pre-registered results are collected, in paper style with captions, in [docs/RESULTS.md](docs/RESULTS.md). Headline real-data findings from the committed aggregates in `reports/` (run over the open MERFISH dataset):

| Result | Value | Source |
|---|---|---|
| Analytical dataset | 1,888,729 cells, 27 donors, 69 sections, 24 subclasses | `reports/seaad_merfish_run_summary.json` (RESULTS.md Table 1) |
| Top enriched neighbor pair | L4 IT–L5 IT, mean z = 31.20 ± 1.74 | `reports/seaad_merfish_top_pairs.csv` (RESULTS.md Table 2) |
| Top depleted neighbor pair | L2/3 IT–Oligodendrocyte, mean z = −55.32 ± 3.44 | `reports/seaad_merfish_top_pairs.csv` (RESULTS.md Table 2) |
| Niche detection | 8 stable niches per section in all 69 sections; largest-niche fraction 0.202 ± 0.033 | `reports/seaad_merfish_niche_summary.csv` (RESULTS.md Table 3) |
| Niche–progression associations | No niche survives the pre-registered FDR criterion (min BH q = 0.467 across 8 niches); niche 6 nominal p = 0.0445 but permutation q = 0.467 — reported as unconfirmed per the claim rule | `reports/paper1_analysis/niche_progression_results.csv` (RESULTS.md Table 4, Figure 2a) |
| Validation | Suite: 111 passed, 0 failed, 0 skipped (with the optional h5ad reader installed) | RESULTS.md Table 6 |

The pre-registered niche–progression analysis (`docs/ANALYSIS_PLAN.md` + Amendment A1) ran on the frozen donor dataset on 2026-11-28 (RESULTS.md Tables 4–5; artifacts in `reports/paper1_analysis/`). The per-donor niche maps (Figure 1, issue #14) regenerate byte-identically from the staged, manifest-verified h5ad and the committed tables via `figures/make_niche_maps_figure.py` behind a guard that refuses to write when the recomputed abundance matrix diverges from the committed one; the summary figure (Figure 2a, issue #22) and the progression curves (Figure 2b, issue #12) regenerate byte-identically from committed artifacts via `figures/make_niche_progression_summary_figure.py` and `figures/make_progression_curves_figure.py`, the associational findings summary is [docs/NICHE_PROGRESSION_SUMMARY.md](docs/NICHE_PROGRESSION_SUMMARY.md) (issue #23), and the draft Paper 1 manuscript outline is [docs/MANUSCRIPT_OUTLINE.md](docs/MANUSCRIPT_OUTLINE.md) (issue #13; pending scientific-owner review). Remaining: the sensitivity families (#18–#21).

### Planned work (issue-mapped)

| Planned work | Expected outcome | Issues |
|---|---|---|
| SEA-AD MERFISH ingestion, QC, and donor freeze | A fixed, versioned analytical dataset spanning the pseudo-progression score. | #5 (done), #15 (done), #16 (done), #17 (done), #2 |
| Spatial niche detection per donor | Quantitative niche maps per donor and disease stage. | #3 (done), #14 (done) |
| Niche–progression association modeling | Identification of neighborhoods that remodel along pseudo-progression. | #7 (plan), #10 (model), #6, #8, #12, #22, #23 |
| Sensitivity and null analyses | Negative-control niches and label-shuffle nulls; no causal claims. | #9, #1, #19 (harness), #20, #21, #18 |
| Results package and manuscript | Frozen results package, reproducibility re-run, Paper 1 outline. | #4, #11 (done), #13 (drafted) |

**Current status:** the open SEA-AD MTG MERFISH dataset (Gabitto et al. 2024; AWS Open Data Registry) is scripted, checksummed, and cached by `scripts/download_seaad.py`; the Paper 1 donor/covariate freeze is committed at `data/manifest.json` with QC artifacts in `reports/paper1_freeze/`; neighbor enrichment and niche detection run end-to-end on real cells via `scripts/analyze_seaad.py` (aggregates in `reports/`). The pre-registered donor-level niche–progression GAM and both null families have been run on the frozen dataset (2026-11-28; `reports/paper1_analysis/`, RESULTS.md Tables 4–5): no niche survives the pre-registered FDR criterion, and the degenerate label-shuffle family is deferred pending a plan amendment (issue #9). The Figure 1 niche maps, the Figure 2a summary figure, the Figure 2b progression curves, and the docs summary are committed (#14/#22/#12/#23); the one-choice sensitivity harness is implemented and smoke-tested (#19), with the sensitivity runs themselves pending (#18, #20, #21).

## What is included

| Path | Contents |
|---|---|
| `src/seaad_niches/spatial.py` | k-NN / radius neighbor-graph construction and neighborhood enrichment z-scores (label-permutation null). |
| `src/seaad_niches/niches.py` | Niche assignment by clustering neighbor-composition vectors (Leiden if installed, deterministic k-means fallback). |
| `src/seaad_niches/progression.py` | Donor-level niche abundance vs. pseudo-progression association (Spearman + score-permutation test). |
| `src/seaad_niches/niche_progression.py` | Pre-registered covariate-adjusted GAM (cubic B-spline + age/sex/PMI), returning effect sizes with uncertainty. |
| `src/seaad_niches/dataset_freeze.py` | Paper 1 donor inclusion, cell/section QC, freeze summary, and hashed manifest machinery. |
| `src/seaad_niches/simulate.py` | Synthetic tissue generator with planted niches and a planted progression gradient. |
| `src/seaad_niches/io.py` | SEA-AD loading interface; raises a clear "requires SEA-AD access" error until `scripts/download_seaad.py` has staged the open dataset (writes `MANIFEST.json`). |
| `src/seaad_niches/download.py` | Public SEA-AD MTG MERFISH download/cache from the AWS Open Data Registry bucket with size + SHA-256 integrity checks. |
| `scripts/download_seaad.py` | One-command download + verification of the open MERFISH h5ad (~500 MB). |
| `scripts/analyze_seaad.py` | Real-data pipeline: per-section neighbor enrichment + niche detection; writes small aggregates to `reports/`. |
| `scripts/freeze_paper1_dataset.py` | Paper 1 donor covariate freeze, QC report, and hashed `data/manifest.json` from the staged h5ad. |
| `Makefile` | `make real-pipeline` = download + analyze + dataset freeze; `make test` runs the suite. |
| `reports/` | Small derived CSV/JSON aggregates from the real-data run (enrichment z-scores, niche summaries). |
| `analysis/sensitivity.py` | One-choice-at-a-time sensitivity harness with an explicit varied-choice log. |
| `figures/make_niche_progression_summary_figure.py` | Deterministic stdlib-SVG generator for the Figure 2a summary forest plot; `--check` verifies the committed figure against regeneration (issue #22). |
| `figures/make_progression_curves_figure.py` | Deterministic stdlib-SVG generator for the Figure 2b progression curves with a refit-verification guard against the committed Table 4; `--check` verifies the committed figure and source table (issue #12). |
| `figures/make_niche_maps_figure.py` | Deterministic stdlib-SVG generator for the Figure 1 per-donor niche maps with an abundance-verification guard against the committed matrix; requires the staged h5ad; the bulky SVG is not committed — it is hash-pinned by `docs/figures/niche_maps.provenance.json`, and `--check` verifies regeneration against that sidecar (issue #14). |
| `tests/` | Synthetic/fixture tests: planted neighbor enrichment, planted niche recovery, planted gradient detection, GAM recovery, sensitivity-harness smoke tests, dataset-freeze criteria/QC/manifest tests, io gating, download/cache machinery (mocked network). |
| `docs/` | Research status, methods scope, pre-registered analysis plan, results, data-access status, data sources/versions, and contribution guidance. |
| `pyproject.toml` / `requirements.txt` | Src-layout package `seaad_niches` (Python >= 3.10); core deps numpy, pandas, scipy, scikit-learn. |
| `CONTRIBUTING.md` | Setup, testing, backlog workflow, code style (ruff), and PR process. |
| `LICENSE` | MIT (copyright Harel Wilner 2026). |

## Use and validation

Install the Python requirements in an isolated environment, then run:

```bash
pip install -e ".[dev]"
python -m pytest -q
```

Real-data pipeline (open data, no DUA):

```bash
make real-pipeline
```

## Keywords

Alzheimer's disease, SEA-AD, MERFISH, spatial transcriptomics, cell niches, computational neuroscience, reproducible research.

## Documentation

- [Introduction for new readers](docs/INTRODUCTION.md)
- [Extended introduction — zero-background guide](docs/EXTENDED_INTRODUCTION.md)
- [Extended methods & materials](docs/METHODS.md)
- [Pre-registered niche–progression analysis plan](docs/ANALYSIS_PLAN.md)
- [Results — captioned paper-style tables](docs/RESULTS.md)
- [Niche–progression findings summary](docs/NICHE_PROGRESSION_SUMMARY.md)
- [Paper 1 manuscript outline (draft)](docs/MANUSCRIPT_OUTLINE.md)
- [Paper 1 analytical dataset freeze](docs/DATASET_FREEZE.md)
- [SEA-AD data access status](docs/DATA_ACCESS.md)
- [Data sources and versions](docs/DATA_SOURCES.md)
