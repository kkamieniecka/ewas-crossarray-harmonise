#!/usr/bin/env python3
"""
14_prepare_clozapine_inputs.py -- inputs for 14_ml_clozapine.py from GEO files.

Reads: GSE237561_ProcessedData_LongitudinalClozapineNormalisedBetaMatrix.csv.gz
       (depositors' normalised betas), a sample table (--samples: one row per
       GSM with the deposited characteristics and the sample's Sentrix id), and
       a GPL13534 position table (--positions: ID, CHR, MAPINFO).
Writes in --out-dir: M.npy (probes x samples, M-values), probes.csv, meta.csv.

Probe QC matches stage 12: autosomal cg probes with a position, minus probes
with a gap >= 0.05 in sorted beta values and >= 5% of samples on each side.
"""
from __future__ import annotations

import argparse, os, sys

import numpy as np
import pandas as pd


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--betas", required=True)
    p.add_argument("--samples", required=True, help="CSV with gsm, sentrix and deposited characteristics")
    p.add_argument("--positions", required=True)
    p.add_argument("--out-dir", required=True)
    a = p.parse_args(argv)
    hdr = pd.read_csv(a.betas, nrows=0).columns
    B = pd.read_csv(a.betas, index_col=0, dtype={c: np.float32 for c in hdr[1:]})
    B.columns = B.columns.str.strip('"'); B.index = B.index.astype(str).str.strip('"')
    meta = pd.read_csv(a.samples, dtype={"participant_id": str}).set_index("sentrix").loc[B.columns]
    ann = pd.read_csv(a.positions, dtype={"CHR": str}).set_index("ID").reindex(B.index)
    auto = ann.CHR.isin([str(i) for i in range(1, 23)]).values & ann.MAPINFO.notna().values & B.index.str.startswith("cg")
    X = B.values.astype(np.float64); n = X.shape[1]; ms = int(np.ceil(0.05 * n))
    gap = (np.diff(np.sort(X, 1), axis=1)[:, ms - 1:n - ms] >= 0.05).any(1)
    keep = auto & ~gap
    Bk = np.clip(B.values[keep], 1e-3, 1 - 1e-3)
    os.makedirs(a.out_dir, exist_ok=True)
    np.save(os.path.join(a.out_dir, "M.npy"), np.log2(Bk / (1 - Bk)).astype(np.float32))
    pd.DataFrame(dict(probe=B.index[keep], chr=ann.CHR[keep].astype(int).values,
                      pos=ann.MAPINFO[keep].astype(int).values)).to_csv(os.path.join(a.out_dir, "probes.csv"), index=False)
    meta.to_csv(os.path.join(a.out_dir, "meta.csv"))
    print(f"{B.shape[1]} samples, {B.shape[0]} deposited probes, {int(auto.sum())} autosomal cg with position, "
          f"{int((auto & gap).sum())} gap-flagged, {int(keep.sum())} kept")
    return 0


if __name__ == "__main__":
    sys.exit(main())
