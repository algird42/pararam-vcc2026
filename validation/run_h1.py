"""Held-out validation of Pararam on H1 human embryonic stem cells (10x Flex).

    python validation/run_h1.py --h1 adata_Training.h5ad --config config.toml --work h1_work [--ablations]

H1 is never used to build a prediction; only its control cells are read, for their mean expression, exactly as for
any new context. The 100 targets in h1_targets.txt are the H1 targets that are absent from the essential-gene
screens of K562, RPE1, HepG2 and Jurkat, so their mix of essentiality resembles a typical genome-wide panel
(about 70% non-essential).

Steps (each is skipped if its output already exists in --work):
  1. real cells: 400 random cells per target and 3,000 control cells (seed 0), genes from h1_genes.txt;
  2. predictions: the variants below, 400 simulated cells per target plus 1,000 control cells;
  3. scoring: cell-eval2 with the vcc2026 profile. Each metric is rescaled so that 0 is the "mean response"
     baseline and 1 is a technical replicate (half of the real cells against the other half).
Writes <work>/h1_scores.csv; copy it to results/ to update the README table.

Needs cell-eval2 and its pdex backend on PATH (`pip install -e ".[validate]"`). About 16 GB RAM for 6,197 genes.
"""
import argparse
import hashlib
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from pararam import cells, config  # noqa: E402
from pararam.model import combine, control_mean, coverage, transfer_sources  # noqa: E402

HERE = Path(__file__).resolve().parent
N_PER, N_CTRL, N_CTRL_PRED = 400, 3000, 1000
CTRL = "non-targeting"
COL = "target"

METRICS = {"overall": "avg_score", "pds": "pds_cosine", "de_jaccard": "de_wilcoxon_sig_jaccard",
           "direction_fidelity": "de_wilcoxon_direction_fidelity_yield_raw",
           "direction_reach": "de_wilcoxon_direction_reach_raw", "lfc_nmae": "de_wilcoxon_lfc_nmae",
           "expr_mse": "expr_mse_unbiased_capped_norm"}


def real_cells(src, out, pert_col):
    """Sample the held-out cells once; the original file is opened read-only and never loaded whole."""
    import anndata as ad
    import scipy.sparse as sp
    if out.exists():
        return
    targets = (HERE / "h1_targets.txt").read_text().split()
    genes = (HERE / "h1_genes.txt").read_text().split()
    a = ad.read_h5ad(src, backed="r")
    lab = a.obs[pert_col].astype(str).values
    rng = np.random.default_rng(0)
    pick = []
    for t, n in [(CTRL, N_CTRL)] + [(t, N_PER) for t in targets]:
        idx = np.where(lab == t)[0]
        if not len(idx):
            print("no cells for", t, flush=True)
            continue
        pick.append(np.sort(rng.choice(idx, n, replace=False)) if len(idx) > n else idx)
    rows = np.sort(np.concatenate(pick))
    gi = pd.Index(a.var_names.astype(str)).get_indexer(genes)
    gi = gi[gi >= 0]
    X = sp.csr_matrix(a[rows].to_memory().X)[:, gi].astype(np.float32)
    r = ad.AnnData(X, obs=pd.DataFrame({COL: pd.Categorical(lab[rows])}, index=[f"c{i}" for i in rows]),
                   var=pd.DataFrame(index=np.asarray(a.var_names.astype(str))[gi]))
    r.write_h5ad(out, compression="gzip")
    print("real cells:", r.shape, flush=True)


def variants(P, genes, perts, cm, ablations):
    S = transfer_sources(P, genes, perts, cm)
    print("source coverage of", len(perts), "targets:", coverage(S), flush=True)
    v3 = {k: S[k] for k in ("cd4t", "xatlas", "feng", "k562_gwps")}
    v1 = {k: S[k] for k in ("cd4t", "xatlas", "feng")}
    V = {"control + target knockdown": combine({"none": np.zeros_like(S["cd4t"])}, perts, genes, cm, 1.0)[0],
         "Pararam v1 (CD4+ T, X-Atlas, Feng), x1": combine(v1, perts, genes, cm, 1.0)[0],
         "Pararam v3, x1": combine(v3, perts, genes, cm, 1.0)[0],
         "Pararam v3, x1.3 (final)": combine(v3, perts, genes, cm, 1.3)[0]}
    if ablations:
        names = {"cd4t": "CD4+ T", "xatlas": "X-Atlas", "feng": "Feng", "k562_gwps": "K562 GWPS"}
        for k in v3:
            V[f"v3 without {names[k]}, x1"] = combine({j: s for j, s in v3.items() if j != k}, perts, genes, cm, 1.0)[0]
        V["v3, x1.6"] = combine(v3, perts, genes, cm, 1.6)[0]
        V["v3 with median instead of mean, x1.3"] = combine(v3, perts, genes, cm, 1.3, reduce=np.nanmedian)[0]
    return V


def sh(cmd, log):
    with open(log, "a") as f:
        f.write("$ " + " ".join(map(str, cmd)) + "\n")
        f.flush()
        if subprocess.run(list(map(str, cmd)), stdout=f, stderr=subprocess.STDOUT).returncode:
            raise SystemExit(f"failed: {' '.join(map(str, cmd))} (see {log})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h1", required=True, help="H1 Perturb-seq AnnData with raw counts (e.g. adata_Training.h5ad)")
    ap.add_argument("--config", default="config.toml")
    ap.add_argument("--work", default="h1_work")
    ap.add_argument("--pert-col", default="target_gene")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--ablations", action="store_true", help="also score leave-one-source-out and other variants")
    args = ap.parse_args()
    import anndata as ad
    W = Path(args.work)
    W.mkdir(parents=True, exist_ok=True)
    log = W / "cell-eval.log"
    real = W / "h1_real.h5ad"
    real_cells(args.h1, real, args.pert_col)

    r = ad.read_h5ad(real)
    genes = r.var_names.astype(str).values
    lab = r.obs[COL].astype(str).values
    perts = np.array(sorted(set(lab) - {CTRL}))
    ctrl = r[lab == CTRL].copy()
    cm = control_mean(ctrl.X)
    V = variants(config.load(args.config), genes, perts, cm, args.ablations)

    ev = ["--preset", "vcc2026", "--set", f"num_threads={args.threads}", "--set", "de.backend=pdex"]
    base, bundle = W / "baseline", W / "bundle"
    if not (base / "baseline.h5ad").exists():
        sh(["cell-eval2", "baseline", "-ar", real, "-o", base, "--save-pred", base / "baseline.h5ad", *ev], log)
    if not (bundle / "manifest.json").exists():
        sh(["cell-eval2", "prep-real-bundle", "--real", real, "--baseline", base / "baseline.h5ad", "-o", bundle, *ev], log)

    out = W / "h1_scores.csv"
    rows = pd.read_csv(out).to_dict("records") if out.exists() else []
    done = {(x["model"], x["fingerprint"]) for x in rows}
    for name, D in V.items():
        key = hashlib.md5(np.ascontiguousarray(D, np.float32).tobytes()).hexdigest()[:12]
        if (name, key) in done:
            continue
        pred = dict(delta=D, perts=perts, genes=genes, ctrl_mean=cm)
        p = W / f"pred_{key}.h5ad"
        cells.generate(ctrl, pred, n_controls=N_CTRL_PRED, target_col=COL).write_h5ad(p)
        od = W / f"run_{key}"
        if not (od / "agg_results.csv").exists():
            sh(["cell-eval2", "run", "-ap", p, "-ar", real, "-o", od, *ev], log)
        if not (od / "score.csv").exists():
            sh(["cell-eval2", "score", "--user-agg", od / "agg_results.csv", "--real-bundle", bundle,
                "-o", od / "score.csv"], log)
        s = pd.read_csv(od / "score.csv").set_index("metric")["from_replicate"]
        raw = pd.read_csv(od / "agg_results.csv").set_index("statistic").loc["mean"]
        row = dict(model=name, fingerprint=key, **{m: round(float(s[k]), 3) for m, k in METRICS.items()})
        row["expr_mse_raw"] = round(float(raw[METRICS["expr_mse"]]), 3)
        row["lfc_nmae_raw"] = round(float(raw[METRICS["lfc_nmae"]]), 3)
        rows.append(row)
        pd.DataFrame(rows).to_csv(out, index=False)
        os.remove(p)
        print(name, {m: row[m] for m in METRICS}, flush=True)
    print(pd.DataFrame(rows).drop(columns="fingerprint").to_string(index=False))


if __name__ == "__main__":
    main()
