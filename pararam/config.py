"""Paths to input data, read from a TOML file (see config.example.toml)."""
import tomllib
from dataclasses import dataclass
from pathlib import Path


@dataclass
class Paths:
    vcc_dir: Path          # extracted VCC 2026 data: <folder>/context_<X>.h5ad, pert_counts.csv, gene_names.csv
    cd4t_lfc: Path         # CD4+ T Perturb-seq log2FC table (.npz)
    xatlas_dir: Path       # X-Atlas/Orion per-context tables: hct116.npz, hek293t.npz
    feng_genomewide: Path  # Feng 2026 genome-wide CRISPRi log2FC table (.npz)
    k562_gwps: Path        # K562 GWPS raw pseudobulk subset (.npz from scripts/prepare/extract_k562_gwps.py)
    out_dir: Path          # where predictions and cells are written


def load(path):
    with open(path, "rb") as f:
        raw = tomllib.load(f)["paths"]
    base = Path(path).resolve().parent
    return Paths(**{k: (base / Path(v).expanduser()).resolve() for k, v in raw.items()})
