# Results

**Generated 2026-12-23 by executing this repository's own test suite against the
current working tree.**

## Verification run

| Metric | Value |
|---|---|
| Tests passed | **79** |
| Tests failed | 0 |
| Errors | 0 |
| Skipped | 0 |
| Wall clock | 17.39 s |
| Environment | Python 3.11.2, CPU-only, no GPU, optional `anndata` 0.12.19 installed |

Reproduce with:

```bash
PYTHONPATH=$PWD:$PWD/src pytest -q
```

## What this establishes

- The code imports cleanly and **79 tests pass with 0 failures**, 0 skipped.
- The suite includes synthetic recovery of the pre-registered donor-level
  GAM, an end-to-end smoke test of the one-choice sensitivity harness,
  fixture tests for the Paper 1 dataset-freeze criteria, QC, and manifest
  machinery, and null-family known-answer/equivalence tests.
- The committed Figure 2a summary SVG
  (`docs/figures/niche_progression_summary.svg`) is pinned to byte-identical
  regeneration from the committed measured results CSV, with a
  staleness-detection negative control (`--check` fails on a mutated figure).
- The docs summary (`docs/NICHE_PROGRESSION_SUMMARY.md`) is guarded by
  number-consistency and no-causal-language tests.
- The repository's own checks pass on this tree: `ruff check src tests tools`
  is clean, and `tools/check_test_count.py` confirms that the counts quoted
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
  this suite, not something the suite verifies.
- **The test suite passing is not evidence the research is correct.** It is
  evidence the code is internally consistent.

## Reproducing

```bash
PYTHONPATH=$PWD:$PWD/src pytest -q
python figures/make_niche_progression_summary_figure.py --check
ruff check src tests tools
python tools/check_test_count.py
```
