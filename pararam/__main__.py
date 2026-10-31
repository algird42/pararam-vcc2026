"""Command line:
    python -m pararam predict --config config.toml [D E F]   -> <out_dir>/pararam_<X>.npz
    python -m pararam cells   --config config.toml [D E F]   -> <out_dir>/cells/pararam_<X>.h5ad
    python -m pararam merge   --config config.toml [D E F]   -> <out_dir>/cells/prediction_<XYZ>.h5ad
"""
import argparse
import time

import numpy as np

from . import cells, config
from .model import CONTEXTS, predict_context


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def main():
    ap = argparse.ArgumentParser(prog="pararam", description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("command", choices=["predict", "cells", "merge"])
    ap.add_argument("contexts", nargs="*", default=["D", "E", "F"])
    ap.add_argument("--config", default="config.toml")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    P = config.load(args.config)
    cdir = P.out_dir / "cells"
    cdir.mkdir(parents=True, exist_ok=True)
    for ctx in args.contexts:
        if ctx not in CONTEXTS:
            ap.error(f"unknown context {ctx}; expected one of {''.join(CONTEXTS)}")
    if args.command == "predict":
        for ctx in args.contexts:
            res = predict_context(ctx, P)
            np.savez_compressed(P.out_dir / f"pararam_{ctx}.npz", **res)
            log(ctx, "targets:", len(res["perts"]), "| coverage:", res["coverage"],
                "| no source:", int(res["fallback_mean"].sum()))
    elif args.command == "cells":
        for ctx in args.contexts:
            pred = np.load(P.out_dir / f"pararam_{ctx}.npz", allow_pickle=True)
            a = cells.generate(P.vcc_dir / CONTEXTS[ctx] / f"context_{ctx}.h5ad", pred, ctx, seed=args.seed)
            path = cdir / f"pararam_{ctx}.h5ad"
            a.write_h5ad(path, compression="gzip")
            log(ctx, "cells:", a.shape, "->", path)
    else:
        import anndata as ad
        m = cells.merge([ad.read_h5ad(cdir / f"pararam_{c}.h5ad") for c in args.contexts])
        path = cdir / f"prediction_{''.join(args.contexts)}.h5ad"
        m.write_h5ad(path, compression="gzip")
        log("merged:", m.shape, "->", path)


if __name__ == "__main__":
    main()
