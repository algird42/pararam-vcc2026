"""End-to-end runs on a tiny synthetic dataset: generic predict -> cells, and the VCC flow.
    python -m pytest tests    or    python tests/test_smoke.py
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
GENES = np.array([f"G{i}" for i in range(40)])
TARGETS = {"D": ["G1", "G2", "G3"], "E": ["G4", "G5"], "F": ["G6", "NOSRC"]}


def make_data(d, rng):
    import anndata as ad
    V = d / "vcc"
    (V / "vcc_2026_controls").mkdir(parents=True)
    (V / "vcc_2026_controls_final").mkdir()
    pd.DataFrame({"gene": GENES}).to_csv(V / "vcc_2026_controls" / "gene_names.csv", index=False)
    rows = []
    for ctx, tg in TARGETS.items():
        X = rng.poisson(rng.gamma(1, 3, len(GENES)), (60, len(GENES))).astype(np.float32)
        ad.AnnData(X, var=pd.DataFrame(index=GENES)).write_h5ad(V / "vcc_2026_controls_final" / f"context_{ctx}.h5ad")
        rows += tg
    pd.DataFrame({"target_gene": sorted(set(rows))}).to_csv(V / "vcc_2026_controls_final" / "pert_counts.csv", index=False)
    S = d / "src"
    (S / "xatlas").mkdir(parents=True)
    tg = [f"G{i}" for i in range(1, 7)]
    lfc = lambda n, g: rng.normal(0, 0.3, (n, g)).astype(np.float16)  # noqa: E731
    np.savez(S / "cd4t.npz", target=np.repeat(tg[:4], 3), cond=np.tile(["Rest", "Stim8hr", "Stim48hr"], 4),
             genes=GENES[:30], lfc=lfc(12, 30), n_de=np.ones(12))
    np.savez(S / "feng.npz", keys=np.array(tg[2:]), genes=GENES[5:], lfc=lfc(4, 35))
    for n in ("hct116", "hek293t"):
        np.savez(S / "xatlas" / f"{n}.npz", perts=np.array(tg[::2]), genes=GENES, delta=lfc(3, 40),
                 ctrl_mean=rng.uniform(0, 2, 40).astype(np.float32))
    k_gene = np.array(["non-targeting"] * 4 + ["G1", "G1", "G5", "G6"])
    np.savez(S / "k562.npz", X=rng.gamma(1, 2, (8, 40)).astype(np.float32), gene=k_gene, var_gene_name=GENES)
    cfg = d / "config.toml"
    cfg.write_text("[paths]\n" + "\n".join(f'{k} = {json.dumps(str(v))}' for k, v in {
        "vcc_dir": V, "cd4t_lfc": S / "cd4t.npz", "xatlas_dir": S / "xatlas", "feng_genomewide": S / "feng.npz",
        "k562_gwps": S / "k562.npz", "out_dir": d / "out"}.items()))
    return cfg


def test_end_to_end():
    import anndata as ad
    with tempfile.TemporaryDirectory() as t:
        d = Path(t)
        cfg = make_data(d, np.random.default_rng(0))
        run = lambda *a: subprocess.run([sys.executable, "-m", "pararam", *map(str, a)], cwd=ROOT, check=True)  # noqa: E731
        run("vcc", "--config", cfg, "D", "E", "F")
        z = np.load(d / "out" / "pararam_D.npz", allow_pickle=True)
        assert z["delta"].shape == (7, 40) and np.isfinite(z["delta"].astype(float)).all()
        assert z["fallback_mean"].sum() == 1          # NOSRC has no source
        i, j = list(z["perts"]).index("G1"), 1
        assert np.isclose(z["delta"][i, j], np.log1p(0.15 * np.expm1(z["ctrl_mean"][j])) - z["ctrl_mean"][j], atol=1e-2)
        m = ad.read_h5ad(d / "out" / "cells" / "prediction_DEF.h5ad")
        assert m.shape == (3 * 7 * 400, 40)
        assert (m.obs["target_gene"].astype(str) != "non-targeting").all()

        # generic interface: any control h5ad and a target list
        ctrl = d / "vcc" / "vcc_2026_controls_final" / "context_E.h5ad"
        (d / "t.txt").write_text("G1\nG4\nNOSRC\n")
        run("predict", "--config", cfg, "--controls", ctrl, "--targets", d / "t.txt", "--out", d / "p.npz")
        run("cells", "--controls", ctrl, "--pred", d / "p.npz", "--out", d / "c.h5ad", "--n-cells", 50)
        z2 = np.load(d / "p.npz", allow_pickle=True)
        assert list(z2["perts"]) == ["G1", "G4", "NOSRC"] and z2["fallback_mean"].tolist() == [False, False, True]
        assert ad.read_h5ad(d / "c.h5ad").shape == (60 + 3 * 50, 40)


if __name__ == "__main__":
    test_end_to_end()
    print("ok")
