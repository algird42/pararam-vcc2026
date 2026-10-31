# Method and validation

## Why transfer instead of training

All 300 final targets in each test context (D, E, F) are absent from the essential-gene screens of K562, RPE1,
HepG2 and Jurkat, the lines available for training; 70–72% are close to non-essential. A model trained on those
lines has nothing to learn about these targets. Public genome-scale screens in other cell types do measure most of
them, so Pararam carries their responses over.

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

- **Cell line:** H1 human embryonic stem cells from VCC 2025 (Arc Institute), 10x Flex, the same platform as the 2026 test.
- **Targets:** 100 targets not screened in K562, RPE1, HepG2 or Jurkat, with essentiality close to the final set
  (68 / 24 / 8% by essentiality bins vs 70 / 20 / 10% in the final). Sources cover 98 of them.
- **Prediction:** exactly as for the test, using only the four sources and H1 control cells as input.
- **Scoring:** official `cell-eval` with the vcc2026 profile, 400 cells per target, on 6,197 genes (the full 14,221
  genes did not fit in 15 GB of memory).
