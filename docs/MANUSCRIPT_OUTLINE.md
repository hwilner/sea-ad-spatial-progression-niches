# Paper 1 Manuscript Outline (draft)

**Tracking:** issue #13 (umbrella: issue #4).
**Status:** draft structure only, gated on scientific-owner review. This
document authorizes no submission step; venue and submission decisions
remain with the repository scientific owner.
**Series position:** **Paper 1 of 4** in the SEA-AD spatial progression
series.

## Series position and cross-paper reuse

Paper 1 establishes the open-data foundation of the series: the SEA-AD MTG
MERFISH analytical freeze (`data/manifest.json`, criteria version
`paper1-freeze-v1`), the per-section niche-detection pipeline with the
Amendment A1 cross-section alignment, the donor-level covariate table, and
the pre-registered niche–progression GAM with its null families
(`docs/ANALYSIS_PLAN.md`, issue #7).

Papers 2–4 (scientific scope set by the repository scientific owner, not by
this outline) reuse from this paper:

- the frozen, hash-verified analytical dataset and its scripted
  regeneration path (`scripts/download_seaad.py`,
  `scripts/freeze_paper1_dataset.py`, `data/manifest.json`);
- the aligned niche labels and the donor-by-niche abundance matrix
  (`reports/paper1_analysis/`, Amendment A1);
- the donor covariate table (`reports/paper1_freeze/donor_covariates.csv`);
- the pre-registered modeling and null machinery (`src/seaad_niches/`)
  with its integrity guards (test suite, `tools/check_test_count.py`,
  CI workflow).

Anything beyond these reusable assets — in particular every downstream
scientific question of Papers 2–4 — is owned by the series planning cards,
not by this outline.

## Section-by-section outline

### Title (working)

"Microanatomical niche abundance along the Alzheimer's disease
pseudo-progression continuum in the SEA-AD MTG MERFISH atlas: a
pre-registered donor-level association study."

### Abstract (planned structure)

1. Background: Alzheimer's disease remodels the spatial neighborhoods
   cells live in, not only cell-type abundances.
2. Question: do donor-level niche abundances in the middle temporal gyrus
   change along the pseudo-progression continuum, adjusted for donor age,
   sex, and postmortem interval?
3. Design in one sentence: open SEA-AD MTG MERFISH atlas → frozen
   analytical dataset → per-section niche detection → pre-registered
   donor-level GAM with permutation null families.
4. Result placeholder: the **completed** headline (no niche survives the
   pre-registered FDR criterion; niche 6 nominal-only per the claim rule —
   RESULTS.md Table 4).
5. Conclusion placeholder: associations only; the robustness family is
   pending (issues #18–#21).

### 1. Introduction

- Spatial neighborhood remodeling in Alzheimer's disease; the SEA-AD MTG
  MERFISH atlas (Gabitto et al. 2024).
- The microanatomical niche concept; why the donor — not the cell — is the
  unit of replication.
- Gap: progression-associated neighborhood remodeling in human MTG.
- This paper's question, pre-registered design, and series position
  (Paper 1 of 4; reuse statement above).
- Source material: `docs/INTRODUCTION.md`, `docs/EXTENDED_INTRODUCTION.md`.

### 2. Methods

- Dataset and access (open MERFISH, no DUA): `docs/DATA_ACCESS.md`,
  `docs/DATA_SOURCES.md`.
- Analytical freeze and inclusion/exclusion criteria:
  `docs/DATASET_FREEZE.md`, `reports/paper1_freeze/` (completed).
- Neighbor graphs, neighborhood enrichment, niche detection, and the
  k-means fallback rationale: `docs/METHODS.md`.
- Amendment A1 cross-section alignment and donor-level aggregation
  (completed 2026-11-28).
- Pre-registered GAM formula and null design: `docs/ANALYSIS_PLAN.md`
  (issue #7); both null families executed 2026-11-28.
- Reproducibility: manifest hashing, pinned seeds, byte-regenerable
  figures, the test suite, the test-count guard, and CI.

### 3. Results

Numbered against the committed artifacts of `docs/RESULTS.md`. Sections
referencing analyses that are not yet complete stay placeholders until
their analysis children complete (per the dependency note on issue #13);
no number enters this outline that is not already a committed, measured
artifact.

- 3.1 Analytical dataset (Table 1, Table 1A) — completed.
- 3.2 Neighborhood-enrichment sanity check (Table 2) — completed.
- 3.3 Niche detection and stability (Table 3) — completed.
- 3.4 Niche maps along the continuum (Figure 1) — **pending issue #14**.
- 3.5 Niche–progression associations (Table 4; Figure 2a summary,
  Figure 2b curves) — completed (measured 2026-11-28 run; both figures
  byte-regenerable from committed artifacts).
- 3.6 Null families (Table 5) — donor-shuffle family completed; the
  label-shuffle family was executed exactly as pre-registered, found
  numerically degenerate, and is deferred pending the Amendment A2 owner
  decision (issue #9).
- 3.7 Sensitivity and robustness family (Table 5 rows) — **pending issues
  #18–#21**; effect-direction stability summary pending issue #18.
- 3.8 Computational validation record (Table 6) — completed and
  maintained per run.

### 4. Discussion (structure)

- Interpretation of the null headline under the pre-registered claim
  rule.
- Niche 6 as a nominal-only association: why the claim rule withholds
  confirmation.
- Consistency with the enrichment sanity check (Tables 2–3).
- Robustness statement — **pending the sensitivity family
  (issues #18–#21)**.

## Limitations

- **Correlational design.** All outputs are donor-level associations; no
  causal or mechanistic claim is licensed. The pseudo-progression score
  is a cross-sectional ordering, not longitudinal time: an ordering of
  donors cannot be read as change within a person, and no temporal or
  interventional interpretation is available from this design.
- Donor-level n = 27 limits power; spline flexibility is bounded by the
  pre-registered basis count.
- The label-shuffle null family is degenerate as pre-registered (sections
  are nested within donors), so one of the two pre-registered null
  families is not yet informative; the repair is an owner plan amendment
  (issue #9).
- Sensitivity of the niches to graph and detection choices (neighbor
  count, radius, niche count) is pre-planned but not yet run
  (issues #18–#21).
- A single brain region (MTG) and a single platform (MERFISH);
  generalization beyond them is out of scope for Paper 1.
- Age metadata are right-censored at 90+; the freeze uses the documented
  lower-bound encoding (`age = 90`) and retains the censoring flag for
  audit.

## Data and code availability

- Open dataset on the AWS Open Data Registry; scripted, checksummed
  access (`scripts/download_seaad.py`).
- Code, frozen manifest, and committed artifacts in this repository;
  figures regenerate byte-identically from committed artifacts; the
  full results-package re-run from the frozen manifest is issue #11
  (pending).

## References (placeholders)

- Gabitto et al. 2024 (SEA-AD MTG MERFISH atlas).
- Method references per the `docs/METHODS.md` decision guide.

## What this outline does not do

- It takes no submission step; venue and submission decisions remain with
  the repository scientific owner (issue #4 boundary).
- Results-referencing sections for pending analyses (Figure 1, the
  sensitivity family) remain placeholders until their analysis children
  complete; nothing here invents, simulates, or estimates a result.
