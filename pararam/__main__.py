"""Pararam v3 command line.

Any cell context:
    python -m pararam predict --config config.toml --controls ctrl.h5ad --targets targets.txt --out pred.npz
    python -m pararam cells   --controls ctrl.h5ad --pred pred.npz --out cells.h5ad

  ctrl.h5ad holds raw counts of unperturbed cells of the new context. If it also holds perturbed cells, pass
  --pert-col and --control-label to pick the controls. targets.txt lists gene symbols, one per line.

VCC 2026 contexts (A-F), from the extracted challenge data set in config.toml (vcc_dir):
    python -m pararam vcc --config config.toml D E F   -> out_dir/pararam_<X>.npz, cells/, cells/prediction_DEF.h5ad
"""
import argparse
import time
from pathlib import Path

import numpy as np

from . import cells, config
from .model import CONTEXTS, predict_h5ad, predict_vcc_context


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def read_controls(path, pert_col, control_label):
    import anndata as ad
    a = ad.read_h5ad(path)
    return a if pert_col is None else a[a.obs[pert_col].astype(str).values == control_label].copy()


def main():
    ap = argparse.ArgumentParser(prog="pararam", description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    p = sub.add_parser("predict", help="mean response of every target in one context")
    p.add_argument("--config", default="config.toml")
    p.add_argument("--controls", required=True)
    p.add_argument("--targets", required=True)
    p.add_argument("--out", required=True)
    c = sub.add_parser("cells", help="simulate single cells from a prediction")
    c.add_argument("--controls", required=True)
    c.add_argument("--pred", required=True)
    c.add_argument("--out", required=True)
    c.add_argument("--n-cells", type=int, default=cells.N_CELLS)
    c.add_argument("--seed", type=int, default=0)
    for q in (p, c):
        q.add_argument("--pert-col")
        q.add_argument("--control-label", default="non-targeting")
    v = sub.add_parser("vcc", help="predict, simulate and merge VCC 2026 contexts")
    v.add_argument("contexts", nargs="*", default=["D", "E", "F"])
    v.add_argument("--config", default="config.toml")
    v.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    if args.command == "predict":
        P = config.load(args.config)
        perts = Path(args.targets).read_text(encoding="utf-8").split()
        res = predict_h5ad(P, args.controls, perts, args.control_label, args.pert_col)
        np.savez_compressed(args.out, **res)
        log("targets:", len(perts), "| coverage:", res["coverage"], "| no source:", int(res["fallback_mean"].sum()),
            "->", args.out)
    elif args.command == "cells":
        pred = np.load(args.pred, allow_pickle=True)
        a = cells.generate(read_controls(args.controls, args.pert_col, args.control_label), pred,
                           n_cells=args.n_cells, seed=args.seed)
        a.write_h5ad(args.out, compression="gzip")
        log("cells:", a.shape, "->", args.out)
    else:
        import anndata as ad
        P = config.load(args.config)
        if P.vcc_dir is None:
            ap.error("set vcc_dir in the config for the vcc command")
        bad = [x for x in args.contexts if x not in CONTEXTS]
        if bad:
            ap.error(f"unknown contexts {bad}; expected some of {''.join(CONTEXTS)}")
        cdir = P.out_dir / "cells"
        cdir.mkdir(parents=True, exist_ok=True)
        for ctx in args.contexts:
            res = predict_vcc_context(ctx, P)
            np.savez_compressed(P.out_dir / f"pararam_{ctx}.npz", **res)
            log(ctx, "targets:", len(res["perts"]), "| coverage:", res["coverage"],
                "| no source:", int(res["fallback_mean"].sum()))
            a = cells.generate(P.vcc_dir / CONTEXTS[ctx] / f"context_{ctx}.h5ad", res, ctx, seed=args.seed)
            a.write_h5ad(cdir / f"pararam_{ctx}.h5ad", compression="gzip")
            log(ctx, "cells:", a.shape)
        m = cells.merge([ad.read_h5ad(cdir / f"pararam_{c}.h5ad") for c in args.contexts])
        path = cdir / f"prediction_{''.join(args.contexts)}.h5ad"
        m.write_h5ad(path, compression="gzip")
        log("merged:", m.shape, "->", path)


if __name__ == "__main__":
    main()
