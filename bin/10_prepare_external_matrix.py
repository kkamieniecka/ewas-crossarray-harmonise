#!/usr/bin/env python3
"""
10_prepare_external_matrix.py -- build the stage-01 input contract for an
EXTERNAL dataset whose processed matrices are deposited, so that stages 04 to
06 can run on it unchanged.

Stage 01 normally harmonises from IDATs with minfi. For an external validation
dataset the depositors' own normalised matrices are used instead, and the
harmonised panel is taken as the intersection of the probes present in the two
platform matrices. That is the same operation stage 01 performs
(minfi::combineArrays reduces to the shared manifest content), applied to
already-normalised input. The substitution is recorded in provenance.json so it
is never mistaken for a rerun of stage 01.

Writes the contract stages 04/05 expect:
  mval.f64 / mval_dims.json   column-major float64, probes x samples
  pheno_used.csv              one row per sample, in matrix column order
  probe_annotation.csv        probe, chr, pos, sorted by genomic position

Usage
  python 10_prepare_external_matrix.py --panel shared \
      --out-dir results/GSE142512/harmonised_shared
  python 10_prepare_external_matrix.py --panel epic \
      --out-dir results/GSE142512/native_epic
"""
from __future__ import annotations

import argparse, gzip, json, os, sys
from datetime import date

import numpy as np
import pandas as pd

DATA = "data/GSE142512"


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--panel", choices=["shared", "epic", "450k"], required=True)
    p.add_argument("--data-dir", default=DATA)
    p.add_argument("--meta", default="gse142512_samples.csv")
    p.add_argument("--out-dir", required=True)
    return p.parse_args(argv)


def read_matrix(path, keep=None):
    df = pd.read_csv(path, sep="\t", index_col=0, low_memory=False)
    df.index = df.index.astype(str).str.strip('"')
    if keep is not None:
        df = df.loc[df.index.intersection(keep)]
    return df.astype(np.float32)


def main(argv=None):
    a = parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    shared = set(pd.read_csv(os.path.join(a.data_dir, "probes_shared.txt"), header=None)[0])

    meta = pd.read_csv(a.meta)
    meta["sentrix"] = meta["title"].str.extract(r"\[(\d{9,12}_R\d{2}C\d{2})\]")[0]
    meta["plat"] = meta["platform"].map({"GPL13534": "450K", "GPL21145": "EPIC"})
    meta = meta.set_index("sentrix")

    parts = []
    if a.panel in ("shared", "450k"):
        parts.append(read_matrix(os.path.join(a.data_dir, "GSE142512_Mvalues.normalized.450K.txt.gz"),
                                 shared if a.panel == "shared" else None))
    if a.panel in ("shared", "epic"):
        parts.append(read_matrix(os.path.join(a.data_dir, "GSE142512_Mvalues.normalized.EPIC.txt.gz"),
                                 shared if a.panel == "shared" else None))
    if len(parts) == 2:
        common = parts[0].index.intersection(parts[1].index)
        M = pd.concat([parts[0].loc[common], parts[1].loc[common]], axis=1)
    else:
        M = parts[0]
    del parts

    # annotation: 450K manifest carries chr/pos for every shared probe
    man = pd.read_csv(os.path.join(a.data_dir, "GPL13534_manifest.csv.gz"), skiprows=7,
                      usecols=["IlmnID", "CHR", "MAPINFO"], low_memory=False)
    man = man.dropna(subset=["CHR", "MAPINFO"])
    man = man[man.IlmnID.isin(M.index)]
    man["CHR"] = man.CHR.astype(str)
    man = man[man.CHR.isin([str(i) for i in range(1, 23)])]
    man["MAPINFO"] = man.MAPINFO.astype(float).astype(int)
    man = man.rename(columns={"IlmnID": "probe", "CHR": "chr", "MAPINFO": "pos"})
    man = man.sort_values(["chr", "pos"], key=lambda s: s.astype(int) if s.name == "chr" else s)
    M = M.loc[man.probe.values]

    cols = [c for c in M.columns if c in meta.index]
    M = M[cols]
    ph = meta.loc[cols].reset_index()
    ph = pd.DataFrame(dict(Sample=ph["sentrix"], Subject_ID=ph["subject id"].astype(str),
                           Array_Type=ph["plat"], age=pd.to_numeric(ph["age"], errors="coerce"),
                           t1d_status=ph["t1d status"], sex=ph["Sex"],
                           timepoint=pd.to_numeric(ph["disease time point"], errors="coerce")))
    keep = ph.age.notna().values
    ph = ph[keep].reset_index(drop=True)
    M = M.loc[:, np.array(cols)[keep]]

    X = np.asfortranarray(M.values.astype(np.float64))
    X.tofile(os.path.join(a.out_dir, "mval.f64"))
    with open(os.path.join(a.out_dir, "mval_dims.json"), "w") as fh:
        json.dump(dict(nrow=X.shape[0], ncol=X.shape[1],
                       rownames=list(M.index), colnames=list(M.columns)), fh)
    ph.to_csv(os.path.join(a.out_dir, "pheno_used.csv"), index=False)
    man.to_csv(os.path.join(a.out_dir, "probe_annotation.csv"), index=False)

    prov = dict(script=os.path.basename(__file__), date=date.today().isoformat(),
                accession="GSE142512", panel=a.panel, n_probes=int(X.shape[0]),
                n_samples=int(X.shape[1]), n_subjects=int(ph.Subject_ID.nunique()),
                platforms=ph.Array_Type.value_counts().to_dict(),
                outcome_balance=ph.drop_duplicates("Subject_ID").t1d_status.value_counts().to_dict(),
                source="depositor-normalised M-value matrices; harmonised panel = probe intersection, "
                       "NOT a rerun of stage 01 from IDATs",
                annotation="GPL13534 manifest v1.1, autosomes only")
    with open(os.path.join(a.out_dir, "provenance.json"), "w") as fh:
        json.dump(prov, fh, indent=1)
    print(json.dumps(prov, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
