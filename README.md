# Pararam v3

Pararam is a perturbation response model built for the [Virtual Cell Challenge 2026](https://virtualcellchallenge.org/).
It predicts how the transcriptome of a cell context changes after a CRISPRi knockdown of a target gene.

Pararam has no trained network. The final test targets were never measured in the challenge's own cell
lines, so Pararam borrows the response of each target from public Perturb-seq screens in other cell types
and carries it over to the new context as a fold change.

## The recipe

For every target gene in a context:

1. **Collect the response from four public sources** (see [docs/data.md](docs/data.md)):
   - CD4+ T Perturb-seq, primary human T cells, 10x Flex (Zhu, Dann et al., Cell 2026)
   - X-Atlas/Orion, HCT116 and HEK293T (Xaira, 2025)
   - Feng 2026 genome-wide CRISPRi screen in iPSC
   - K562 genome-wide Perturb-seq, GWPS (Replogle et al., Cell 2022)
2. **Transfer each response to the context as a fold change.** The source's log2 fold change of every gene is
   applied to that gene's mean expression in the context's control cells (log1p CP10k space, pseudocount 0.05).
3. **Average the sources with equal weights**, gene by gene, ignoring sources that lack the target or gene.
4. **Scale the averaged delta by 1.3.**
5. **Knock the target gene down to 15%** of its control expression.
6. Targets that no source covers (1 of 300 per final context) get the mean response of the other targets.

The context's control cells are used only as input, for their mean expression. No challenge data is used for
fitting. Single cells for submission are then simulated from real control cells: counts are thinned or topped up
to the predicted fold change, 400 cells per target, 25% of cells escaping the knockdown (mean preserved).

More detail: [docs/method.md](docs/method.md).

## Results

Validation on H1 human embryonic stem cells (VCC 2025 data, 10x Flex, the challenge platform), on 100 targets
chosen to resemble the final test set (non-essential, not screened in K562, RPE1, HepG2 or Jurkat).
Scores from the official `cell-eval` (vcc2026 profile), 400 cells per target; 0 = baseline, 1 = perfect.

| Model | Overall | PDS | DE Jaccard | Direction fidelity | Direction reach | LFC NMAE |
|---|---:|---:|---:|---:|---:|---:|
| Control + target knockdown | −0.04 | −0.01 | 0.05 | −0.06 | −0.08 | −0.12 |
| Pararam v1 (CD4+ T, X-Atlas, Feng), ×1 | 0.19 | 0.65 | 0.04 | 0.52 | −0.02 | −0.04 |
| v3, 4 sources, ×1 | 0.235 | 0.76 | 0.05 | 0.53 | 0.10 | −0.03 |
| **v3, ×1.3 (final)** | **0.243** | **0.80** | 0.07 | 0.57 | 0.06 | −0.06 |

Full table with ablations: [results/h1_validation.csv](results/h1_validation.csv). Coverage of the 300 final
targets per context: CD4+ T 287, X-Atlas 150, Feng 185, K562 GWPS 277.

## Limitations

- **Magnitude is weak.** Pararam ranks targets well (PDS ≈ 0.80) but its predicted shifts are larger and noisier than
  the real ones: expression MSE is above the baseline (raw 2.4 vs about 1.0) and LFC NMAE is slightly negative.
  Leaderboard leaders score near 0.33 mainly by predicting small, correctly placed shifts.
- **Cell-type mismatch.** None of the sources matches the cell types of the test contexts, so target-specific
  signal in the transferred response is small.
- **Validation set is small.** 100 targets on one cell line; differences under about 0.01 overall are within noise.

## Usage

```bash
pip install -e .                          # numpy, pandas, scipy, anndata; add [prepare] for h5py
cp config.example.toml config.toml        # point it at your data, see docs/data.md

python -m pararam predict --config config.toml D E F   # -> output/pararam_<X>.npz (delta, perts, genes, ctrl_mean)
python -m pararam cells   --config config.toml D E F   # -> output/cells/pararam_<X>.h5ad, 400 cells per target
python -m pararam merge   --config config.toml D E F   # -> output/cells/prediction_DEF.h5ad, controls removed
```

The merged file is the input to `vcc prep` from the challenge toolkit.

## Repository layout

```
pararam/             the model
  sources.py         loading and transferring the four sources
  transfer.py        fold-change transfer and target knockdown
  model.py           the v3 recipe for one context
  cells.py           simulating single cells for submission
scripts/prepare/     turning the raw public downloads into the compact tables the model reads
docs/                data sources, method and validation protocol
results/             validation metrics
tests/               end-to-end run on a tiny synthetic dataset
```

No data or predictions are included. Challenge data is subject to the challenge terms, and X-Atlas/Orion is under
a non-commercial license.

## License

Code: MIT, see [LICENSE](LICENSE). Each data source keeps its own license, see [docs/data.md](docs/data.md).
