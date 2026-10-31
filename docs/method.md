# Method and validation

## Why transfer instead of training

The cell types Pararam was built for had no perturbation data, and the genes to predict were mostly non-essential,
so they were also absent from the essential-gene screens of the cell lines available for training (K562, RPE1,
HepG2, Jurkat). A model trained on those lines has nothing to learn about these targets. Public genome-scale screens
in other cell types do measure most of them, so Pararam carries their responses over instead of learning a mapping.

## Fold-change transfer

Let `m_T(g)` be the mean log1p(CP10k) expression of gene `g` in the context's control cells and `l(g)` the source's
log2 fold change for a target. The predicted shift is

```
delta(g) = log1p( max(0, 2^l(g) * (expm1(m_T(g)) + 0.05) - 0.05) ) - m_T(g)
```

so a gene keeps its relative change, scaled to how strongly it is expressed in the new context. For X-Atlas, which
publishes log1p-space shifts with its own control means, the fold change is first recovered from those.

## Combining

The four transferred responses are averaged gene by gene with equal weights (`nanmean`). On the validation set:

- adding K562 GWPS to the three v1 sources: overall 0.190 → 0.235;
- dropping any one source lowers the score (without CD4+ T 0.216, without X-Atlas 0.219, without Feng 0.231);
- the median instead of the mean is worse (0.211);
- weighting K562 ×2 or keeping only its significant genes is worse (0.188–0.229).

The scale ×1.3 was chosen on the same set (×1 0.235, ×1.3 0.243, ×1.6 0.244); ×1.3 keeps MSE lower than ×1.6 for
the same overall score. The target gene is set to 15% of control (CRISPRi typically leaves 5–15%).

## Single cells

Each predicted cell is a resampled real control cell of the context. A gene whose expression should drop is
thinned binomially; a gene that should rise gets extra Poisson counts in proportion to its share of the library.
25% of cells escape the knockdown; the responders are pushed further so the mean equals the prediction.

## Validation protocol

`validation/run_h1.py` runs the whole check end to end.

- **Cell type:** H1 human embryonic stem cells (Arc Institute Perturb-seq, 10x Flex). None of the sources contains it.
- **Targets:** the 100 H1 targets (`validation/h1_targets.txt`) that are absent from the essential-gene screens of
  K562, RPE1, HepG2 and Jurkat. Their essentiality mix is close to a genome-wide panel (68 / 24 / 8% across
  essentiality bins against 70 / 20 / 10%). Sources cover 98 of them.
- **Real cells:** 400 random cells per target and 3,000 control cells (seed 0).
- **Prediction:** exactly as for any new cell type: only the four sources and the mean expression of the H1 control
  cells. 400 simulated cells per target plus 1,000 control cells.
- **Scoring:** `cell-eval2` with the vcc2026 profile, DE backend pdex, on the 6,197 genes in `validation/h1_genes.txt`
  (the full 14,221 genes did not fit in 15 GB of memory). Each metric is rescaled so that 0 is the mean-response
  baseline and 1 is a technical replicate.

The numbers in `results/h1_validation.csv` come from the original research code. That code took the H1 control
mean from a pseudobulk of all H1 control cells rather than from the 3,000 sampled ones, so a rerun with
`run_h1.py` may differ slightly.
