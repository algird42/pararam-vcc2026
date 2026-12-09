# Pararam

**Zero-shot prediction of CRISPRi transcriptional responses in a cell type where no perturbation has been measured.**

![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-3776ab)
![Code license: MIT](https://img.shields.io/badge/code%20license-MIT-green)
![Data: one source non-commercial](https://img.shields.io/badge/data-one%20source%20non--commercial-orange)
![Model: v3](https://img.shields.io/badge/model-v3-2a78d6)

Pararam takes a new cell type, given only as a few thousand unperturbed cells, and a list of genes to knock down. For each
gene it predicts how the expression of the whole transcriptome shifts after a CRISPRi knockdown. It then simulates
single cells with that response. Nothing is trained on the new cell type: the response of each gene is borrowed from
four public genome-scale Perturb-seq screens in other cell types and transferred as a fold change.

On held-out human embryonic stem cells, a cell type none of the sources contains, Pararam v3 scores **0.243** on a
combined scale where 0 is the standard "mean response" baseline and 1 is a technical replicate of the real experiment.
Its strongest point is telling perturbations apart: perturbation discrimination **0.80**.
This is a validation score, not an untouched test score: H1 was also used to choose among a few variants, including
the source set and the global scale (×1, ×1.3, ×1.6, which differ by 0.009), so it is slightly optimistic. With the
scale fixed at ×1 the score is 0.235.

The [technical report](docs/REPORT.md) covers the full study: 130 scored runs across all protocols (two H1 panels,
leave-one-line-out benchmarks and proxy studies), the models that were tried and rejected, and why.

> **Licensing note.** The code is MIT. One of the four data sources, X-Atlas/Orion (Xaira Therapeutics), is
> licensed **CC BY-NC-SA 4.0 (non-commercial)**. Check its terms before any commercial use of the model or its
> predictions. See [Data and licenses](#data-and-licenses).

---

## Contents

- [The problem](#the-problem)
- [How it works](#how-it-works)
- [Results](#results)
- [Strengths and limitations](#strengths-and-limitations)
- [Models compared](#models-compared)
- [Quick start](#quick-start)
- [Repository layout](#repository-layout)
- [Data and licenses](#data-and-licenses)

## The problem

Perturb-seq measures how every gene in a cell responds when one gene is switched off. Such screens are expensive and
exist for only a handful of cell lines. A new cell type of interest, such as a patient-derived line, a primary immune
cell or a differentiated cell, usually has no perturbation data at all. The question is:

> Given only unperturbed cells of a new cell type, predict the expression profile of that cell type after a
> knockdown of gene *X*, for hundreds of genes *X*.

Three things make this hard:

1. **No training signal in the target cell type.** Any model has to transfer knowledge from other cell types.
2. **Most knockdowns are weak.** In a typical genome-wide panel about 70% of genes are non-essential. Their knockdowns
   change only a handful of genes, and the change is close to the measurement noise.
3. **Responses are partly cell-type specific.** The same knockdown can move different genes, or the same genes by
   different amounts, depending on what the cell expresses.

A prediction is useful if it ranks the right genes as changed, gets the direction of change right, and keeps
different perturbations distinguishable from each other. The metrics below measure exactly these properties.

## How it works

```mermaid
flowchart LR
    subgraph S["Public Perturb-seq screens: log2 fold change per target and gene"]
        A["CD4+ T cells<br/>primary, 10x Flex"]
        B["HCT116 + HEK293T<br/>X-Atlas/Orion"]
        C["iPSC<br/>genome-wide screen"]
        D["K562<br/>genome-wide Perturb-seq"]
    end
    N["New cell type<br/>unperturbed cells only"] --> M["Mean expression<br/>of each gene"]
    A & B & C & D --> T["Fold-change transfer<br/>onto the new baseline"]
    M --> T
    T --> E["Equal-weight mean<br/>over available sources"]
    E --> K["Scale x1.3<br/>target gene to 15%"]
    K --> P["Predicted shift<br/>per target and gene"]
    P --> G["Single-cell simulation<br/>from real control cells"]
```

**1. Fold-change transfer.** Each source reports, for every target, the log2 fold change of each gene against its own
controls. Pararam applies that fold change to the gene's mean expression in the new cell type:

```
delta(g) = log1p( 2^lfc(g) * (expm1(m(g)) + 0.05) - 0.05 ) - m(g)
```

where `m(g)` is the mean log1p(CP10k) expression of gene *g* in the new controls. A relative change is a better
invariant across cell types than an absolute one. A gene that is barely expressed in the new cell type cannot fall
much, and a highly expressed gene moves more in absolute terms.

**2. Equal-weight ensemble.** The four transferred responses are averaged gene by gene, skipping sources that did
not measure that target or gene. The sources cover different targets (in a typical 300-gene panel K562 covers 277,
X-Atlas 150) and their errors are partly independent, so the mean is better than any single source.

**3. Calibration.** The ensemble mean is scaled by 1.3, because averaging shrinks responses. The target gene itself
is set to 15% of its control expression, which is typical residual expression after CRISPRi. Targets that no source
covers (about 1 in 300) get the mean response of the other targets.

**4. Single cells.** Each predicted cell is a resampled real control cell. Genes that should fall are thinned
binomially, and genes that should rise get extra Poisson counts. 25% of the cells escape the knockdown, and the rest
respond more strongly so that the mean is unchanged. This keeps realistic library sizes, sparsity and cell-to-cell
variation.

The method has two global parameters, the scale and the knockdown level. They are not fitted per gene or per
target, and there is no learned network. Details: [docs/method.md](docs/method.md).

## Results

### Validation design

- **Held-out cell type:** H1 human embryonic stem cells, 10x Flex. None of the four sources contains this cell
  type, and H1 is used only as a target: its control cells give the baseline expression, its perturbed cells are the
  ground truth.
- **Realistic targets:** the 100 H1 targets that are absent from the essential-gene screens of K562, RPE1, HepG2 and
  Jurkat. Their mix of essentiality matches a typical genome-wide panel (68 / 24 / 8% across essentiality bins), so
  the validation is not inflated by strong, easy perturbations.
- **Official scorer:** [cell-eval](https://pypi.org/project/cell-eval2/) with 400 simulated cells per target. Every
  metric is rescaled so that **0 is the mean-response baseline** (each target predicted as the average response of
  all targets) and **1 is a technical replicate** (half of the real cells scored against the other half).
- **Reproducible:** `validation/run_h1.py` rebuilds the whole check from the raw H1 file.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/ladder_dark.svg">
  <img alt="Overall score on held-out H1: control 0.038 below baseline, v1 0.190, v3 0.235, final v3 at x1.3 0.243" src="docs/img/ladder_light.svg">
</picture>

| Model | Overall | Perturbation discrimination | DE gene overlap | Direction fidelity | Direction reach | LFC error |
|---|---:|---:|---:|---:|---:|---:|
| Control + knockdown only | −0.04 | −0.01 | 0.05 | −0.06 | −0.08 | −0.12 |
| Pararam v1: three sources | 0.190 | 0.65 | 0.04 | 0.52 | −0.02 | −0.04 |
| Pararam v3: four sources, ×1 | 0.235 | 0.76 | 0.05 | 0.53 | 0.10 | −0.03 |
| **Pararam v3, ×1.3 (final)** | **0.243** | **0.80** | 0.07 | **0.57** | 0.06 | −0.06 |

The ×1.3 scale was chosen on this same H1 panel, so the final row is a validation score, not an independent test.

What the metrics mean:

- **Perturbation discrimination:** for each target, how many other targets are farther from the true response than
  the prediction is. It measures whether perturbations stay distinguishable.
- **DE gene overlap:** Jaccard overlap between genes called differentially expressed in predicted and real cells.
- **Direction fidelity:** the share of predicted DE genes that move in the right direction.
- **Direction reach:** how deep into the real DE genes the prediction stays at least 90% sign-correct.
- **LFC error:** normalised mean absolute error of the log fold changes of DE genes. Expression MSE is also scored;
  every variant here is at the baseline floor (0) for it.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/ablation_dark.svg">
  <img alt="Leave-one-source-out: removing K562 costs 0.045, CD4+ T 0.019, X-Atlas 0.016, Feng 0.004" src="docs/img/ablation_light.svg">
</picture>

Every source adds signal. The largest gain comes from the K562 genome-wide screen: it covers most targets, and on
these targets its transferred response is the closest to the truth (cosine 0.19–0.21 against 0.11–0.13 for the
other sources). Full table with all variants:
[results/h1_validation.csv](results/h1_validation.csv).

## Strengths and limitations

**Strengths**

- **Works with no data in the target cell type** apart from unperturbed cells, which are cheap to collect.
- **Keeps perturbations distinguishable** (discrimination 0.80) and gets the direction of change right for most
  predicted DE genes (fidelity 0.57).
- **Transparent and auditable.** Every predicted value traces back to measured fold changes in named public
  datasets. There are two global parameters and no hidden training state.
- **Cheap.** No training and no GPU: a prediction is a few array operations over the source tables.
- **Extensible.** A new screen becomes a fifth source by adding one loader function.

**Limitations**

- **Magnitudes are too large and noisy.** Expression MSE stays at the baseline floor (raw MSE 2.4 against about 1.0
  for the baseline), and LFC error is slightly worse than the baseline. Shrinking the prediction toward zero lowers MSE
  but destroys the DE-gene metrics, so a single global scale cannot fix both (see below).
- **The shared component is missing.** A large part of the real response of weak knockdowns is a shift common to
  all targets in that cell type: 61% of DE gene calls fall on genes that respond to 10 or more targets. Sources
  from other cell types barely predict this shift (correlation 0.13).
- **Coverage is uneven.** A target measured only in X-Atlas or Feng gets a noisier estimate than one present in all
  four sources.
- **Validated on one cell type.** 100 targets in H1; differences below about 0.01 in overall score are within noise.

## Models compared

Every alternative below was tested on held-out data, most with a stop rule fixed before the run. None beat v3 by
more than noise. The full study, with the reasoning behind each decision, is in the
**[technical report](docs/REPORT.md)**.

| Model | What it adds | Held-out result | Verdict |
|---|---|---|---|
| **Pararam v3, ×1.3** | four sources, equal weights | **0.243** on H1 | **final** |
| Pararam v1 | three sources, no K562 | 0.190 on H1 | superseded |
| Agreement-weighted v3 | source weights from cross-source agreement | 0.245 on H1 | within noise, not adopted |
| Shrinkage toward zero or the shared response | lower MSE | 0.07–0.12 on H1 | DE metrics collapse first |
| CRM, gated mixture of experts | learned per-target gates over sources | 0.083 vs 0.163 on strong H1 targets | wins on essential lines, loses on H1 |
| Gene-level gradient boosting | learned per-gene corrections | 0.11 vs 0.17 on strong H1 targets | fits the essential-target regime |
| PIE, pretrained model | gene-knowledge embeddings, no target data | cosine 0.017 vs 0.051 | below baseline even with oracle scaling |
| Seven published models (GEARS, State, CellFlow, TxPert, scGen, CPA, PIE) | learned representations | all below same-gene transfer in a new cell line | no transfer across cell types |
| pararam_v4, trainable transfer operator | low-rank map between contexts | 0.229 vs 0.244 on H1; structure at permutation null | no signal to learn |
| PCA denoising of v3 | keep only shared components | 0.202 vs 0.244 on H1 | removes the useful signal |
| sci-Plex-GxE as a fifth source | 21 more test targets | replicates at chance | failed quality control |

**Why they fail.** On targets like the test set, the target-specific response correlates at 0.002–0.02 between
studies, against 0.10–0.13 between donors of one cell type. With that little signal to transfer, learning fits the
essential targets or the shared response, filtering removes the signal with the noise, and pretrained models without
measured data for the target fall back to a generic answer. Averaging independent sources discards the least.

## Quick start

```bash
pip install -e .                         # numpy, pandas, scipy, anndata
pip install -e ".[prepare]"              # + h5py, fsspec for the data preparation scripts
cp config.example.toml config.toml       # point it at the source tables, see docs/data.md
```

Predict and simulate for any cell type:

```bash
python -m pararam predict --config config.toml --controls my_controls.h5ad --targets targets.txt --out pred.npz
python -m pararam cells --controls my_controls.h5ad --pred pred.npz --out pred_cells.h5ad
```

`my_controls.h5ad` holds raw counts of unperturbed cells. If it also has perturbed cells, add
`--pert-col target_gene --control-label non-targeting`. `pred.npz` contains `delta` (targets × genes, shift in
log1p CP10k), `perts`, `genes`, `ctrl_mean` and per-source `coverage`.

From Python:

```python
from pararam import config, predict_h5ad
pred = predict_h5ad(config.load("config.toml"), "my_controls.h5ad", ["IRF3", "ATM", "KDR"])
pred["delta"].shape   # (3, n_genes)
```

Reproduce the validation (needs `pip install -e ".[validate]"` and about 16 GB of RAM):

```bash
python validation/run_h1.py --h1 adata_Training.h5ad --config config.toml --work h1_work --ablations
```

## Repository layout

```
pararam/              the model
  sources.py          loaders for the four public screens, each returning a transferred response
  transfer.py         fold-change transfer and target knockdown
  model.py            the v3 ensemble: transfer, average, scale, knock down
  cells.py            single-cell simulation from real control cells
scripts/prepare/      raw public downloads -> compact tables the model reads
validation/           held-out H1 check: targets, genes, end-to-end script
results/              H1 scores: headline table and the 49 runs on the main H1-100 panel (subset of the 130)
docs/                 technical report, data sources, method, figure script
tests/                end-to-end run on a tiny synthetic dataset
```

## Data and licenses

No data or predictions are included. All four sources are public; the preparation scripts download or read them
and keep only what the model needs. See [docs/data.md](docs/data.md).

| Source | Cell type | Reference | License |
|---|---|---|---|
| CD4+ T Perturb-seq | primary human CD4+ T cells | Zhu, Dann et al., *Cell* 2026 | MIT |
| X-Atlas/Orion | HCT116, HEK293T | Xaira Therapeutics, 2025 | **CC BY-NC-SA 4.0 (non-commercial)** |
| Genome-wide CRISPRi screen | iPSC | Feng et al., 2026 | see the dataset |
| Genome-wide Perturb-seq (GWPS) | K562 | Replogle et al., *Cell* 2022 | CC BY 4.0 |

Code: MIT, see [LICENSE](LICENSE). **The MIT license covers the code only, not the data.** X-Atlas/Orion is
CC BY-NC-SA 4.0: non-commercial use only, with attribution and share-alike. Predictions made with v3 include its
signal; for commercial reuse, drop this source (a three-source variant scores 0.219 on H1 instead of 0.243) or
get permission from Xaira Therapeutics. Check the Feng et al. dataset terms as well.

## Background

Pararam was built over a few days as an entry to the Virtual Cell Challenge 2026, where the test cell types had no
public perturbation data. The `python -m pararam vcc` command reproduces the submitted predictions from the
challenge files.
