# Pararam: technical report

*Status: 31 October 2026. Final model: Pararam v3, scale ×1.3.*

This report documents how Pararam was built, how every candidate model was evaluated, and why most of the
alternatives that looked promising did not beat a simple, transparent transfer model. It is written for a reader who
wants to judge the decisions, not just reuse the code.

## Summary

- **Task.** Predict the transcriptome-wide response to CRISPRi knockdown of hundreds of genes in a cell type where no
  perturbation has ever been measured, given only its unperturbed cells.
- **Final model.** Pararam v3: the measured response of each target in four public genome-scale screens, transferred
  as a fold change onto the new cell type's baseline, averaged with equal weights, scaled ×1.3. No training.
- **Result.** 0.243 overall on 100 held-out targets in H1 embryonic stem cells (0 = mean-response baseline,
  1 = technical replicate), up from 0.190 for the three-source v1. Perturbation discrimination 0.80.
- **Search.** 130 scored runs on two H1 panels, four-line leave-one-out benchmarks, and six proxy studies. Learned
  models (gradient boosting, a gated mixture of experts, ridge and MLP regressors, seven published perturbation
  models including the pretrained model PIE), a trainable transfer operator, PCA denoising and a new data source were all tested.
  None beat v3 by more than noise.
- **Why.** For non-essential genes, the target-specific part of the response barely transfers between cell types
  (correlation 0.002–0.02 between studies, against 0.13 between donors of the same cell type). With so little
  transferable signal, any method that learns, filters or reweights the sources has nothing to fit. The gap to the
  best possible score is a data problem, not a modelling one.

## Contents

1. [Problem and constraints](#1-problem-and-constraints)
2. [Data](#2-data)
3. [Evaluation](#3-evaluation)
4. [Method and how it evolved](#4-method-and-how-it-evolved)
5. [Results: all models](#5-results-all-models)
6. [Negative results and why they are negative](#6-negative-results-and-why-they-are-negative)
7. [What would move the score](#7-what-would-move-the-score)
8. [Limitations of this study](#8-limitations-of-this-study)

## 1. Problem and constraints

The prediction target is the mean expression shift of every gene (about 18,000) after knockdown of each of 300
target genes, in three cell types. Each cell type is given only as unperturbed control cells. A prediction is
submitted as simulated single cells and scored on six metrics (section 3).

Three facts shaped every decision:

1. **No target was measured in any cell line available for training.** The four public lines with genome-scale
   essential screens (K562, RPE1, HepG2, Jurkat) contain none of the 300 targets. About 70% of the targets are
   non-essential (DepMap effect above −0.5 in almost all lines).
2. **No test cell type has a public genome-scale screen.** Every source is a different cell type, so every
   prediction is a transfer across cell types.
3. **Weak perturbations dominate.** A quarter of the validation targets have six or fewer significant genes.

## 2. Data

### Sources used by the final model

| Source | Cell type | Platform | Targets used | Coverage of a 300-target panel |
|---|---|---|---|---|
| CD4+ T Perturb-seq (Zhu, Dann et al. 2026) | primary CD4+ T, 3 states, 4 donors | 10x Flex | 11,526 | 287 |
| K562 GWPS (Replogle et al. 2022) | K562 | 10x 3′ | ~9,900 (549 extracted) | 277 |
| Feng 2026 genome-wide CRISPRi | iPSC | pseudobulk log2FC | ~6,700 | 185 |
| X-Atlas/Orion (Xaira 2025) | HCT116, HEK293T | 10x Flex | 8,987 / 4,297 | 150 |

### Data evaluated and rejected as sources

| Source | Why rejected |
|---|---|
| sci-Plex-GxE kinome screen (GSE225775), glioblastoma lines A172, T98G, U87MG | Replicates no more reproducible than chance (section 6.6) |
| Fibroblast CRISPRi/a (Sengstack et al. 2026) | Covers 9 of 300 targets, strong response in 2 |
| Primary macrophages (GSE301119) | Donors disagree: median correlation of significant genes between donors −0.4 |
| THP-1 | No reproducible response in the matching primary cells to validate against |

### Validation data

H1 human embryonic stem cells (Perturb-seq, 10x Flex, the same platform as the test). None of the sources contains
this cell type, so it is used only as a held-out target.

## 3. Evaluation

### Metrics

All six metrics come from `cell-eval` (vcc2026 profile) and are rescaled so that **0 is the mean-response baseline**
(every target predicted as the average response of all targets) and **1 is a technical replicate** (half the real
cells against the other half). Overall is their mean.

| Metric | Question it answers |
|---|---|
| PDS, perturbation discrimination | Is the prediction for a target closer to its own true response than to other targets'? |
| DE Jaccard | Do predicted and real cells call the same genes differentially expressed? |
| Direction fidelity | What share of predicted DE genes move in the right direction? |
| Direction reach | How far into the real DE genes does the prediction stay at least 90% sign-correct? |
| LFC NMAE | How large is the error in log fold changes of DE genes? |
| Expression MSE | How large is the error in mean expression? Clipped at 0. |

### Protocols

Scores are only comparable within one protocol: the targets, cell counts, genes and the baseline and replicate ends
of the scale all differ.

| Protocol | Targets | Role |
|---|---|---|
| **A. H1-100** | 100 H1 targets absent from the four lines' essential screens; essentiality mix 68 / 24 / 8% vs 70 / 20 / 10% in the test | Model selection for the final. Closest to the test |
| B. H1-50 | 50 H1 targets present in the four lines' screens, mostly essential | Early H1 check; strong targets, inflated |
| C. LOCO on 4 lines | 200 shared essential targets; one of K562, RPE1, HepG2, Jurkat held out | Developing the transfer method |
| D. Proxies | No cell simulation: cosine with truth, quick MSE, structure tests | Cheap screens with stop rules fixed in advance |

Every protocol holds the target cell type out completely: it never contributes to sources, feature selection or
learned parameters. H1 served for model selection among a small number of variants (which sources, which global
scale), never for fitting per-gene or per-target values.
Differences below about 0.01 overall on H1 are within noise (one seed, 100 targets).

## 4. Method and how it evolved

**Stage 1. Transfer between the four lines (protocol C).** Directly copying a target's response from another line
scores 0.27. Three changes brought it to 0.55:

- **M3, covariance transfer.** Whiten the source response with the source control covariance, re-colour it with the
  target control covariance (k = 50 components), average over source lines.
- **M1, fold-change transfer.** Carry relative rather than absolute changes.
- **M5, knockdown heterogeneity.** Leave 25% of simulated cells unperturbed and strengthen the rest, keeping the mean.

Averaging three source lines beat the single most similar line (0.79 vs 0.67 on a quick score), and weighting lines by
control similarity hurt. This "average everything, weight nothing" lesson held until the end.

**Stage 2. Sources that contain the test targets (v1).** The test targets are not in the four lines, so the source
set was replaced with genome-scale screens that do contain them: CD4+ T, X-Atlas and Feng. They publish fold changes
without control covariances, so only fold-change transfer applies. Equal-weight average, ×1, target set to 15%
of control. H1-100: 0.190.

**Stage 3. A fourth source (v3).** K562 GWPS covers 277 of 300 targets, and on H1 its transferred response is the
closest to the truth of all sources (cosine 0.19–0.21 vs 0.11–0.13). Adding it with equal weight: 0.235. Scale ×1.3
compensates for the shrinkage that averaging causes: 0.243.

```
delta(p, g) = 1.3 · mean_s [ log1p( 2^lfc_s(p,g) · (expm1(m(g)) + 0.05) − 0.05 ) − m(g) ]
delta(p, p) = log1p( 0.15 · expm1(m(p)) ) − m(p)
```

`m(g)`: mean log1p(CP10k) of gene *g* in the new controls; the mean over sources skips missing values. Targets
without any source (1 in 300) get the mean response of the others.

## 5. Results: all models

### Best model per protocol

| Protocol | Best model | Overall | Reference points |
|---|---|---:|---|
| **A. H1-100** | **Pararam v3, ×1.3 (final)** | **0.243** | v1 0.190; control −0.038 |
| B. H1-50 | 4-line transfer + CD4+ T 33%, ×1 | 0.241 | v1 0.168; CRM 0.083 |
| C. LOCO, 4 lines | M3 + M1 + M5 | 0.55 | direct copy 0.27; control −0.37 |
| D. Proxies | none passed | | PCA, trainable transfer, PIE, sci-Plex all stopped; PCA and transfer later scored on H1, both below v3 |

### Protocol A, H1-100: main models and variants

| Model | Overall | PDS | DE Jaccard | Fidelity | Reach | LFC NMAE |
|---|---:|---:|---:|---:|---:|---:|
| **Pararam v3, ×1.3 (final)** | **0.243** | **0.803** | 0.074 | 0.573 | 0.064 | −0.058 |
| v3, source weights by agreement² | 0.245 | 0.781 | 0.073 | 0.570 | 0.099 | −0.051 |
| v3, ×1.6 | 0.244 | 0.796 | 0.089 | 0.585 | 0.084 | −0.091 |
| v3, ×1 | 0.235 | 0.764 | 0.045 | 0.533 | 0.096 | −0.030 |
| v3 without Feng | 0.231 | 0.736 | 0.071 | 0.569 | 0.074 | −0.064 |
| v3 without X-Atlas | 0.219 | 0.686 | 0.075 | 0.540 | 0.040 | −0.029 |
| v3 without CD4+ T | 0.216 | 0.713 | 0.082 | 0.536 | 0.051 | −0.088 |
| v3, median of sources | 0.211 | 0.711 | 0.034 | 0.518 | 0.038 | −0.035 |
| K562 GWPS alone | 0.198 | 0.662 | 0.103 | 0.578 | 0.095 | −0.248 |
| Pararam v1 (= v3 without K562 GWPS) | 0.190 | 0.651 | 0.039 | 0.517 | −0.019 | −0.044 |
| v1 + genomic neighbours (cis) | 0.189 | 0.647 | 0.037 | 0.513 | −0.017 | −0.047 |
| 0.5 · v1 + 0.5 · mean response | 0.122 | 0.522 | −0.033 | 0.326 | −0.034 | −0.050 |
| v1, ×0.5 | 0.109 | 0.500 | −0.034 | 0.316 | −0.065 | −0.061 |
| v1, ×0.3 | 0.080 | 0.466 | −0.026 | 0.148 | −0.032 | −0.075 |
| control + target knockdown | −0.038 | −0.014 | 0.047 | −0.057 | −0.076 | −0.125 |
| *oracle: true panel-mean response* | *0.002* | 0.036 | 0.048 | −0.012 | −0.014 | −0.045 |
| *oracle: true response* | *1.032* | 1.138 | 0.953 | 1.052 | 0.997 | 1.051 |

Expression MSE is 0 (the clipped floor) for every non-oracle row; raw MSE is 2.4 for v3 against about 1.0 for the
baseline. All 49 protocol A runs on the original bench (a subset of the 130 scored runs; the three late
rebuilt-bench runs below are not in it): [results/h1_all_runs.csv](../results/h1_all_runs.csv).

The agreement-weighted variant (0.245) was not adopted: it adds a fitted weighting for +0.002, which is within noise.

**Late H1 runs on a rebuilt bench.** The trainable transfer operator and PCA denoising were scored on H1 after their
proxy stops, with v3 rerun on the same bench as a reference (cell-eval vcc2026, 400 cells, seed 0):

| Model | Overall | PDS | DE Jaccard | Fidelity | Reach | LFC NMAE | Raw MSE |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Pararam v3, ×1.3 (reference)** | **0.244** | **0.774** | **0.087** | **0.588** | **0.102** | −0.086 | 3.14 |
| pararam_v4, ridge transfer operator, ×1.3 | 0.229 | 0.721 | 0.065 | 0.571 | 0.074 | −0.059 | 2.40 |
| PCA denoising of v3, ×1.3 | 0.202 | 0.627 | 0.031 | 0.523 | 0.077 | −0.044 | 1.95 |

The reference reproduces the original v3 score (0.244 against 0.240–0.243), so the bench is consistent.

### Protocol B, H1-50: learned and structured models

| Model | Overall | PDS | Note |
|---|---:|---:|---|
| 4-line transfer + CD4+ T 33%, ×1 | 0.241 | 0.836 | best on strong targets |
| 4-line transfer, ×0.6 | 0.221 | 0.838 | |
| Gene-level boosting + transfer, half each, ×0.6 | 0.177 | 0.816 | |
| Pararam v1, ×1 | 0.168 | 0.798 | |
| Gene programs, rank 100, ×0.6 | 0.162 | 0.832 | |
| Gene-level boosting alone, ×1 | 0.110 | 0.712 | |
| Per-gene scale fitted on H1 (cross-validated) | 0.099–0.103 | 0.84 | |
| CRM, gated mixture of experts | 0.083 | 0.578 | nested version 0.080 |
| CD4+ T alone, ×1 | 0.080 | 0.521 | |
| Shared response predicted from controls | −0.161 | 0.051 | |
| control | −0.232 | −0.082 | |

### Separate benchmark: published and learned models

A separate set of experiments scored published perturbation models and learned regressors with the same metric
formulas but its own anchors, panels and cell simulators. The numbers are comparable only within this table.

| Model | K562, unseen gene | K562 → RPE1, new cell line |
|---|---:|---:|
| Residual MLP, pathway features + auxiliary task | 0.11–0.15 | −0.18 to −0.24 |
| Ridge, GO + Reactome + control | 0.04–0.10 | −0.20 to −0.28 |
| Ridge GO32 | 0.05 | −0.25 to −0.24 |
| PIE | −0.06 to −0.05 | −0.36 to −0.29 |
| CellFlow | −0.10 to −0.03 | −0.95 to −0.93 |
| TxPert | −0.13 to −0.11 | −0.61 to −0.56 |
| GEARS | −0.21 to −0.19 | −0.26 to −0.24 |
| State | −0.60 to −0.56 | −0.87 to −0.83 |
| **Transfer of the same gene's measured effect** | −0.06 to −0.01 | **−0.03** |
| no change | −0.10 | −0.41 to −0.35 |

In a new cell line every learned model lost to simply transferring the measured effect of the same gene. Adding
HepG2, Jurkat and H1 as training contexts did not change this (RPE1 as a new line: best learned 0.043, transfer 0.167).

## 6. Negative results and why they are negative

Each idea below had a concrete reason to work. Each was tested on held-out data, mostly with a stop rule fixed
before the run. They fail for related reasons, summarised at the end.

### 6.1 Calibrating magnitude by shrinkage

- **Hypothesis.** v3 overshoots: raw MSE 2.4 against 1.0 for the baseline. Shrinking toward zero or toward the
  shared response should lower MSE and NMAE.
- **Result.** ×0.5 and ×0.3 drop overall from 0.190 to 0.109 and 0.080. Blending with the shared response drops it
  to 0.07–0.12. Per-gene scales fitted on H1 with cross-validation: 0.10. Expression MSE stays at the clipped floor
  in every case.
- **Why.** The metrics pull in opposite directions. MSE is minimised at about ×0.3, but DE-gene metrics need ×0.6–1
  to produce detectable shifts. Before MSE crosses the baseline, DE overlap, fidelity and discrimination collapse.
  The shared response is the very thing the baseline already predicts, so moving toward it removes what makes v3
  better than the baseline.

### 6.2 pararam_v4: a trainable transfer operator

- **Hypothesis.** Even if raw responses transfer poorly, a low-rank map learned between contexts (reduced-rank
  ridge: source programs → target programs) could recover structure that averaging misses.
- **Test, before any training.** An information gate on 31 contexts, H1 untouched. For targets shared by two
  studies: does the target-specific residual correlate (r, retrieval), and is the similarity structure between
  targets preserved (Spearman of cosine matrices against 999 target permutations)? Positive control: different
  donors of the same cell type (Feng iPSC).
- **Result.**

  | Pair type | Residual r | Structure |
  |---|---:|---:|
  | Essential targets, between studies | 0.03–0.09 | 0.04–0.35 |
  | Non-essential targets, between studies | 0.002–0.02 | −0.003 to 0.016, near permutation null |
  | Test targets only | 0.011–0.022 | null in all pairs with CD4+ T |
  | Positive control: iPSC donors | 0.10 | 0.13 |

- **Why.** The gate has power: it detects structure between donors and between studies on essential targets. On
  targets like the test set, structure is at chance for every pair with CD4+ T, the source covering 287 of 300
  targets. The little that rises above chance depends on a single context (K562 GWPS) and is 5–10 times below the
  donor ceiling. There is little shared operator to learn.
- **Follow-up: training it anyway.** To close the question, the ridge was trained under leave-one-source-family-out.
  No variant raised the discrimination proxy in any of the 4 folds; at full strength it scores 0.50, chance level,
  the same as a ridge trained on shuffled targets. The least harmful variant (rank 8, lambda 0.1, blend 0.25) was
  frozen and scored once on H1 alongside v3 on the same bench: **0.229 against 0.244** (discrimination 0.721 vs
  0.774). Raw MSE and NMAE improve only through shrinkage toward the shared response.

### 6.3 PCA denoising of v3

- **Hypothesis.** The target-specific part of v3 is noisy. Projecting it onto the main components shared by the
  sources should keep signal and drop noise.
- **Test.** Nested leave-one-source-family-out on the four families, rank 2–16, strength 0.5–1, chosen in an inner
  loop. Rule fixed before the run: go to H1 only if discrimination rises in at least 3 of 4 outer folds.
- **Result.** The inner loop picked no denoising in all four folds. Outer folds: discrimination fell in 4 of 4
  (−0.008 to −0.035 at half strength, down to −0.17 at full). The MSE proxy improved, but only by shrinking, which
  section 6.1 already showed does not pay.
- **H1, scored afterwards on the same bench as v3:** rank 2, blend 0.5 gives **0.202 against 0.244**.
  Discrimination drops from 0.774 to 0.627 and DE overlap from 0.087 to 0.031; raw MSE improves from 3.14 to 1.95,
  but the clipped MSE score stays 0.
- **Why.** The part of v3 that agrees with the truth lies outside the low-rank subspace common to the sources.
  Consistent with 6.2: if structure does not transfer, the shared subspace is mostly the shared response, and
  projecting onto it removes exactly the target-specific signal.

### 6.4 PIE, a pretrained perturbation model

- **Hypothesis.** A model trained on many perturbations with gene-knowledge embeddings can predict unseen targets in
  an unseen context better than raw transfer.
- **Test.** Published checkpoint (trained on HepG2, Jurkat, RPE1), no fine-tuning, H1 given only as anonymous
  control cells. Sanity check first: on 57 K562 targets the run reproduces the published scores (AUPRC 0.457 vs
  0.422, Spearman 0.652 vs 0.662). Stop rule fixed in advance.
- **Result.** Median cosine with the H1 truth 0.017 against 0.051 for v3; better than v3 on 31 of 100 targets. After
  removing the shared response: 0.002. With an oracle scale per target its quick MSE is 1.023, worse than both v3
  (0.992) and the plain baseline (0.948). Cell simulation and full scoring were skipped by the rule.
- **Why.** None of the 100 targets was among its training perturbations, so it had no measured response to anchor
  on. Its predictions for different targets are nearly identical (mean cosine 0.45 between targets) and mostly
  reproduce a generic response. The separate benchmark shows the same for six other published models: without
  measured evidence for the target, gene embeddings do not carry over to a new cell type.

### 6.5 CRM, a gated mixture of experts

- **Hypothesis.** Rather than fixed equal weights, learn per-target gates over the experts (each source split into
  strong genes and tail, plus a shared-response expert predicted from controls). Gates use source strength,
  agreement, target expression, DepMap essentiality and control similarity. Trained to minimise MSE + NMAE.
- **Test.** Leave-one-context-out over five lines and three CD4+ T states, then a fully nested version with no leakage
  of the held-out context into any feature.
- **Result.** CRM beats Pararam on K562, HepG2 and Jurkat (0.20–0.21 vs 0.08–0.17) and lowers raw MSE and NMAE
  everywhere. On H1, the line most like the test, it loses: 0.083 against 0.163. Discrimination drops from 0.78 to
  0.58. Reweighting H1 targets to the test essentiality mix makes its NMAE gain disappear (0.99–1.00, i.e. control
  level). Even an oracle gate tuned on the held-out context barely leaves control on test-like targets.
- **Why.** CRM learns to shrink. Its gains come from essential targets, where sources agree and magnitudes
  transfer. On non-essential targets the best the gates can do is move toward the shared response, which helps
  MSE and hurts every DE-gene metric, the same trade-off as 6.1 with more parameters.

### 6.6 sci-Plex-GxE kinome screen as a fifth source

- **Hypothesis.** A new CRISPRi screen in three more cell lines covering 21 test targets adds independent evidence.
- **Test.** Quality control before use: knockdown efficiency, replicate reproducibility against a permutation
  threshold, transfer between the three lines.
- **Result.** Knockdown works (median 46% of target mRNA left). Replicates exceed the random 95% threshold for 6% of
  targets, where 5% is expected by chance. Transfer between lines: median r about 0. Of the 21 test targets, 2
  pass in one line.
- **Why.** About 40 cells per target per replicate at 1,800–3,200 UMI per cell, with 990 genes detected at 0.5 UMI or
  more, is too shallow to measure weak responses. A source must be reproducible within itself before it can inform
  another cell type.

### 6.7 Smaller ideas

| Idea | Result | Reason |
|---|---|---|
| Learned gene-level model (boosting on 15 pair features) | 0.53 vs 0.80 on a quick score; 0.11 on H1-50 | Learns the essential-target regime of the training lines |
| Weighting sources by agreement (P4) | 0.245 vs 0.243 | Within noise; not worth a fitted weight |
| Weighting lines by control similarity | worse than equal | Similarity of controls does not predict similarity of responses |
| Empirical Bayes, meta-analysis, sign-based shrinkage | 0.60–0.78 vs 0.795 for the mean | Same shrinkage trade-off as 6.1 |
| Gene co-expression modules (WGCNA) | 0.41–0.70 vs 0.795 | Modules from controls do not follow perturbation responses |
| Genomic-neighbour (cis) effects | 0.189 vs 0.190 | Real but tiny contribution |
| Knowledge-graph neighbours for missing targets | 0.40 vs 0.77 for real transfer | Fallback only |
| Filtering K562 to significant genes | 0.188–0.204 vs 0.235 | Weak but correct genes matter for discrimination |

### The common cause

All of these failures point to one measurement. On test-like targets, the target-specific response correlates at
0.002–0.02 between studies, compared with 0.10–0.13 between donors of one cell type. When the signal to transfer is
that small:

- **learning** (CRM, boosting, ridge, MLP, v4) fits the essential targets or the shared response, because that is
  the only learnable structure;
- **filtering** (PCA, significance thresholds, median) removes the little target-specific signal along with the noise;
- **foundation models** without measured evidence for the target fall back to a generic response;
- **shrinkage** improves MSE only by giving up everything else.

Averaging independent sources with equal weights is the method that throws away the least.

## 7. What would move the score

Leading entries scored about 0.33 on the same kind of targets. Their raw metrics show the gap is in magnitude and
sign accuracy (raw NMAE about 0.77 vs 0.96 for v1, reach 0.41 vs 0.15, raw MSE 0.48 vs 1.6), not in DE sets.
Two of the leaders run their own large Perturb-seq screens. Based on this study:

1. **Data from a closer cell type.** When a same-type source exists (CD4+ T predicting a T-cell context), MSE and
   NMAE both fall below control (MSE 0.92–1.00, NMAE 0.72–0.74). This is the only setting where everything improved
   at once.
2. **A model of the shared response.** 61% of significant gene calls fall on genes that respond to 10 or more
   targets, and the true shared response is very stable (split-half correlation 0.91). The shared response of our
   sources correlates with it at only 0.13.
3. **Guide-specific off-target drops.** 86 strong single-gene drops on 44 targets look like guide off-target effects.
   Knowing them would add about +0.02 (oracle 0.212 vs 0.190). They do not reproduce across screens with different
   guides, so they need the guide sequences of the test library.

## 8. Limitations of this study

- **One validation cell type.** H1 is the only held-out cell type with test-like targets; differences under 0.01
  are noise.
- **One seed** for cell simulation per run.
- **6,197 genes** were scored on H1 for memory reasons, not the full transcriptome.
- **Scale chosen on H1.** The global scale (×1, ×1.3, ×1.6) was chosen on the validation set. The three values
  differ by 0.009, so the optimism this adds is small.
- **Older runs** used a normalisation that weakened effects by 10–20%. Rerun with the corrected version, v3 scores
  0.240–0.244 across scales, unchanged within noise.
