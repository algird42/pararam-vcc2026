"""Paths to input data, read from a TOML file (see config.example.toml)."""
import tomllib
from dataclasses import dataclass
from pathlib import Path
from typing import Optional


@dataclass
class Paths:
    cd4t_lfc: Path                  # CD4+ T Perturb-seq log2FC table (scripts/prepare/extract_cd4t.py)
    xatlas_dir: Path                # X-Atlas/Orion per-context tables: hct116.npz, hek293t.npz
    feng_genomewide: Path           # Feng 2026 genome-wide CRISPRi log2FC table (scripts/prepare/prepare_feng.py)
    k562_gwps: Path                 # K562 GWPS raw pseudobulk subset (scripts/prepare/extract_k562_gwps.py)
    out_dir: Path = Path("output")  # where predictions and cells are written
    vcc_dir: Optional[Path] = None  # extracted VCC 2026 data, only for the `vcc` command


def load(path):
    with open(path, "rb") as f:
        raw = tomllib.load(f)["paths"]
    base = Path(path).resolve().parent
    return Paths(**{k: (base / Path(v).expanduser()).resolve() for k, v in raw.items()})
