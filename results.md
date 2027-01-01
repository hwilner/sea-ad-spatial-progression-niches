# Results

**Generated 2027-01-01 by executing this repository's own test suite against the
current working tree.**

## Verification run

| Metric | Value |
|---|---|
| Tests passed | **111** |
| Tests failed | 0 |
| Errors | 0 |
| Skipped | 0 |
| Wall clock | 5.96 s |
| Environment | Python 3.12.12, CPU-only, no GPU, optional `anndata` 0.13.5 installed |

Reproduce with:

```bash
PYTHONPATH=$PWD:$PWD/src pytest -q
```

## What this establishes

- The code imports cleanly and **111 tests pass with 0 failures**, 0 skipped.
- The suite includes synthetic recovery of the pre-registered donor-level
  GAM, an end-to-end smoke test of the one-choice sensitivity harness,
  fixture tests for the Paper 1 dataset-freeze criteria, QC, and manifest
  machinery, and null-family known-answer/equivalence tests.
- The Figure 1 niche-maps generator
  (`figures/make_niche_maps_figure.py`) is pinned by selection-rule,
  sidecar-consistency, rendering-determinism, and refuse-on-divergence
  guard tests; the bulky per-cell SVG is not committed (same convention
  as the alignment map) but is hash-pinned by the committed
  `docs/figures/niche_maps.provenance.json`, and its byte-identical
  regeneration from the staged, manifest-verified h5ad is verified
  out-of-suite by `figures/make_niche_maps_figure.py --check` (the staged
  ~500 MB dataset is required) behind a guard that refuses to write when
  the recomputed abundance matrix diverges from the committed one beyond
  the 1e-9 last-ULP allowance.
- The committed Figure 2a summary SVG
  (`docs/figures/niche_progression_summary.svg`) is pinned to byte-identical
  regeneration from the committed measured results CSV, with a
  staleness-detection negative control (`--check` fails on a mutated figure).
- The committed Figure 2b progression-curves SVG
  (`docs/figures/niche_progression_curves.svg`) and its source table
  (`reports/paper1_analysis/figure2b_progression_curves.csv`) are pinned the
  same way, behind a guard that refits the donor-level GAM from the
  committed abundance matrix and covariate table and refuses to write unless
  the refit agrees with the committed Table 4 within 1e-9; negative controls
  cover a mutated figure, a mutated curve table, and divergent inputs.
- The docs summary (`docs/NICHE_PROGRESSION_SUMMARY.md`) is guarded by
  number-consistency and no-causal-language tests; the draft manuscript
  outline (`docs/MANUSCRIPT_OUTLINE.md`) is guarded by series-position,
  reuse, limitations, and no-causal-language tests.
- The repository's own checks pass on this tree: `ruff check src tests` is
  clean, and `tools/check_test_count.py` confirms that the counts quoted
  by `README.md`, `results.md` and `docs/RESULTS.md` Table 6 match the
  collected suite. The guard is proven able to fail by its own negative
  control and by the stale counts it rejected before this file was updated.
- That is real computational evidence; it is not a biological finding.

## What this does NOT establish

- **No scientific claim is verified by a passing unit test.** These tests check
  that functions behave as specified -- not that a biological or computational
  hypothesis holds.
- **No benchmark, metric, or comparative result was reproduced.** The unit tests
  are not experiments.
- **Coverage was not measured.** A passing suite can still leave large areas
  untested.
- **Statistical significance was not assessed here.** The measured
  niche-progression association analysis and its permutation inference live in
  `reports/paper1_analysis/` and docs/RESULTS.md Tables 4-5, not in this suite.

## Negative and unverified results

Recorded explicitly, so they are not mistaken for successes:

- **No niche-progression model is fit by the test suite.** The measured
  2026-11-28 analysis (RESULTS.md Table 4) found no niche surviving the
  pre-registered FDR criterion; that is a measured result computed outside
  this suite, not something the suite verifies. The Figure 2b refit guard
  and the Figure 1 abundance guard recompute already-committed measured
  artifacts from committed inputs; they introduce no new result.
- **The test suite passing is not evidence the research is correct.** It is
  evidence the code is internally consistent.

## Reproducing

```bash
PYTHONPATH=$PWD:$PWD/src pytest -q
python figures/make_niche_maps_figure.py --check   # needs the staged h5ad
python figures/make_niche_progression_summary_figure.py --check
python figures/make_progression_curves_figure.py --check
ruff check src tests
python tools/check_test_count.py
```
