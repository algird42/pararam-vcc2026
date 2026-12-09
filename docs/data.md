# Data

Pararam v3 reads four public source tables, plus the unperturbed cells of the cell type to predict. Paths are
set in `config.toml`. Nothing here is redistributed.

## VCC 2026 control cells (`vcc_dir`, optional)

Only for the `vcc` command. The extracted challenge download. Expected layout:

```
vcc_2026_controls/gene_names.csv              gene order for all contexts
vcc_2026_controls/context_<A|B|C>.h5ad        control cells, raw counts
vcc_2026_controls/pert_counts.csv             target_gene column: targets to predict
vcc_2026_controls_final/context_<D|E|F>.h5ad
vcc_2026_controls_final/pert_counts.csv
```

Only the mean log1p(CP10k) expression of the control cells is used. Terms: the challenge rules.

## CD4+ T Perturb-seq (`cd4t_lfc`)

Zhu, Dann et al., *Cell* 2026. Genome-wide CRISPRi in primary human CD4+ T cells, 10x Flex, 4 donors,
Rest / Stim8hr / Stim48hr. Open bucket `s3://genome-scale-tcell-perturb-seq/marson2025_data/`, no registration.
License: MIT.

Pararam uses only the `log_fc` layer of `GWCD4i.DE_stats.h5ad` (DESeq2, 33,983 target × condition rows,
10,282 genes, 11,526 targets). `scripts/prepare/extract_cd4t.py` reads it over HTTPS with range requests, so only
that layer is downloaded (about 2.8 GB for all rows, much less with `--targets`):

```bash
python scripts/prepare/extract_cd4t.py data/sources/cd4t_lfc.npz            # all targets
python scripts/prepare/extract_cd4t.py data/sources/cd4t_lfc.npz --targets targets.txt
```

Output keys: `target`, `cond`, `genes`, `lfc` (rows × genes, float16), `n_de`. Rows of the same target are averaged
over the three conditions.

## X-Atlas/Orion (`xatlas_dir`)

Xaira Therapeutics, 2025. CRISPRi (ZIM3) in HCT116 and HEK293T, about 8M cells. Figshare+ 29190726.
License: CC BY-NC-SA 4.0 (non-commercial, as stated on Xaira's
[Hugging Face dataset page](https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion)).

`scripts/prepare/prepare_xatlas.py` reads the PIE-format export (`meta.json`, `delta_p.npy`, `ctrl_means.npy`,
`ctx_ids.npy`, `pert_ids.npy`) and writes `hct116.npz` and `hek293t.npz` with `genes`, `perts`,
`delta` (log1p-space shift vs control) and `ctrl_mean`.

## Feng 2026 genome-wide screen (`feng_genomewide`)

Feng et al., 2026. CRISPRi in iPSC; Pararam uses the genome-wide screen (about 6,700 targets).
Hugging Face dataset `Boom5426/KOLF`, file `feng2026_ipsc_crispri_map/lfc/GenomeWideScreen_LFC_byGene.tsv.gz`.

`scripts/prepare/prepare_feng.py` turns it into an `.npz` with `genes`, `keys` (targets) and `lfc`.

## K562 genome-wide Perturb-seq (`k562_gwps`)

Replogle et al., *Cell* 2022. Figshare+ 20029387, file `K562_gwps_raw_bulk_01.h5ad` (pseudobulk, mean counts per
cell for each target). License: CC BY 4.0.

`scripts/prepare/extract_k562_gwps.py FOLDER TARGETS.txt` keeps the listed targets and all non-targeting rows.
A target list can be made from the challenge files:

```bash
python -c "import pandas as pd; print('\n'.join(sorted(set(pd.concat([pd.read_csv(f)['target_gene'] for f in ['vcc_2026_controls/pert_counts.csv','vcc_2026_controls_final/pert_counts.csv']])))))" > targets.txt
```

## Note on reproducing the competition files

For the competition run, the X-Atlas and Feng tables were restricted to the genes measured in K562, RPE1, HepG2 and
Jurkat, the four lines used earlier in the project. The preparation scripts here keep all genes by default, or the genes in an
optional `GENES.csv`. Predictions made with the full gene set can therefore differ slightly on genes that only
X-Atlas or Feng measure.
