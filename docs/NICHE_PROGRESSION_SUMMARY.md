# Niche–progression findings: docs summary (issue #23)

**Scope:** associational summary of the completed Paper 1 niche–progression
analysis, based on the committed results table
(`reports/paper1_analysis/niche_progression_results.csv`, Table 4 of
`docs/RESULTS.md`) and the summary figure below (issue #22). All statements
are associations only; the pre-registered design (`docs/ANALYSIS_PLAN.md`)
licenses no causal or mechanistic claim.

**Analysis date:** 2026-11-28 (run provenance:
`reports/paper1_analysis/run_provenance.json`).

![Niche–progression summary figure](figures/niche_progression_summary.svg)

**Figure 2a. Niche–progression associations (completed, issue #22).** One
row per aligned niche: the fitted donor-level GAM abundance contrast between
the observed upper and lower pseudo-progression quartiles (0.7325 − 0.2984),
with Wald 95% confidence intervals, donor-shuffle permutation p-values
(B = 10,000, seed 0), and Benjamini–Hochberg q-values across the 8 niches.
Regenerates byte-identically from the committed results table via
`figures/make_niche_progression_summary_figure.py`.

## Headline finding

**No niche abundance shows a progression association that survives the
pre-registered significance criterion.** Across the 8 aligned niches, the
smallest Benjamini–Hochberg q-value is 0.467 (criterion: q < 0.05). The
strongest association, niche 6 (contrast +0.0303 abundance-fraction units,
Wald 95% CI +0.0007 to +0.0599), carries a nominally significant OLS p-value
(0.0445) but does not meet the pre-registered claim rule: its donor-shuffle
permutation p-value is 0.0584 and its BH q-value is 0.467. Per the frozen
plan, niche 6 is therefore reported as a nominal, unconfirmed association —
not a confirmed result. The remaining seven niches have donor-shuffle
p-values ≥ 0.30 and q = 0.797.

## Data and model (as pre-registered)

- **Dataset:** frozen Paper 1 analytical dataset — 27 donors, 69 sections,
  1,887,728 QC-passing cells of the open SEA-AD MTG MERFISH atlas
  (`data/manifest.json`; freeze version `paper1-freeze-v1`).
- **Unit of replication:** the donor. Abundances are donor-level niche
  fractions after Amendment A1 cross-section alignment (k-NN k = 6, 24-subclass
  neighbor composition, k-means k = 8 seed 0 per section; Hungarian alignment
  to the consensus centroids).
- **Model:** per-niche Gaussian GAM — cubic B-spline (4 basis functions) on the
  donor pseudo-progression score, adjusted for donor age, sex, and PMI;
  OLS estimation with classical standard errors.
- **Effect size:** fitted abundance contrast between the observed donor-score
  quartiles, covariates held at cohort means.

## Null families

- **Donor-shuffle null (completed):** 10,000 permutations of progression
  scores across donors (seed 0). Null contrasts center on zero
  (mean −0.0006 to +0.0003, SD 0.014–0.034 across niches), consistent with
  the permutation logic at the donor unit of replication.
- **Label-shuffle null (executed as pre-registered; degenerate):** the
  registered within-donor label permutation preserves each donor's niche
  counts exactly, so the GAM input is mathematically invariant under this
  null (measured: null SD ≤ 1.3 × 10⁻¹⁵, all permutation p = 1). The family
  tests nothing as specified and is **deferred** per the plan's
  failure-handling rule; no post hoc null has been substituted. A repair
  requires a plan amendment (scientific-owner decision, issue #9).

## Robustness status

The pre-planned sensitivity families — niche-detection k/radius (#21),
alternative covariate sets, donor leave-one-out, and region-within-MTG (#20) —
have not been run yet; the one-choice harness is implemented and
smoke-tested (#19), and the effect-direction stability summary (#18) waits on
those runs. The headline finding above should be read together with that
pending robustness work.

## Limitations

- **Associational, cross-sectional design.** Donors are ordered by a
  pseudo-progression score, not observed longitudinally; no statement about
  change over time within any individual is licensed.
- **Donor-level n = 27.** Uncertainty intervals are correspondingly wide;
  the absence of confirmed associations is not evidence of absence.
- **Single region.** All sections are middle temporal gyrus; generalization
  to other regions is untested.
- **Open null-family question.** Until the label-shuffle repair is decided,
  niche-identity dependence is examined only through the donor-shuffle
  family and the pending sensitivity runs.

## Provenance and reproduction

Every number above is copied from the committed, measured artifacts:
`reports/paper1_analysis/niche_progression_results.csv` (Table 4),
`reports/paper1_analysis/donor_shuffle_null_summary.csv`,
`reports/paper1_analysis/label_shuffle_null_summary.csv`, and
`reports/paper1_analysis/run_provenance.json`. The figure regenerates from
the results CSV with:

```bash
python figures/make_niche_progression_summary_figure.py --check
```
