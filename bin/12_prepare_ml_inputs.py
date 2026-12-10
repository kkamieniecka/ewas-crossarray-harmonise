#!/usr/bin/env python3
"""
12_prepare_ml_inputs.py -- inputs for 12_ml_strengthened.py, from GEO files.

Reads (in --data-dir):
  GSE142512_Mvalues.normalized.EPIC.txt.gz, GSE142512_Mvalues.normalized.450K.txt.gz
  GSE142512_family.soft.gz   (platform tables: GPL21145 positions)
and the sample sheet --meta (gse142512_samples.csv).

Writes (in --data-dir):
  epic_M.npy, epic_probes.csv, epic_meta.csv   EPIC samples x complete probes
  probes_shared.txt                            probes also on the 450K matrix
  probe_qc.csv.gz                              per probe: chr, pos, autosomal cg,
                                               gap-hunting flag, shared, qc_pass
  beta_refprobes.csv                           betas at the EpiDISH blood
                                               reference CpGs (for 12_cell_fractions.R)

Probe QC is identical on both panels: autosomal cg probes with a GPL21145
position, minus probes flagged by a gap-hunting filter (Andrews et al. 2016
logic: a gap >= 0.05 in sorted beta values with >= 5% of samples on each side),
which catches SNP-driven and cross-hybridising probes from the data alone.
"""
from __future__ import annotations

import argparse, gzip, io, os, sys

import numpy as np
import pandas as pd


def soft_platform_table(path, gpl):
    buf, cur = None, None
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("^PLATFORM"):
                cur = line.split("=")[1].strip()
            elif line.startswith("^SAMPLE"):
                cur = None
            elif cur == gpl and line.startswith("!platform_table_begin"):
                buf = []
            elif cur == gpl and line.startswith("!platform_table_end"):
                return pd.read_csv(io.StringIO("".join(buf)), sep="\t", usecols=["ID", "CHR", "MAPINFO"],
                                   dtype={"CHR": str}, low_memory=False)
            elif buf is not None:
                buf.append(line)
    raise ValueError(f"{gpl} table not found in {path}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-dir", required=True)
    p.add_argument("--meta", required=True)
    p.add_argument("--epidish-ref", required=True, help="CSV of EpiDISH centDHSbloodDMC.m (row names = CpGs)")
    a = p.parse_args(argv)
    d = a.data_dir

    with gzip.open(os.path.join(d, "GSE142512_Mvalues.normalized.450K.txt.gz"), "rt") as fh:
        fh.readline()
        ids450 = {l.split("\t", 1)[0].strip('"') for l in fh}
    epic = os.path.join(d, "GSE142512_Mvalues.normalized.EPIC.txt.gz")
    with gzip.open(epic, "rt") as fh:
        hdr = [c.strip('"') for c in fh.readline().rstrip("\n").split("\t")]
    # the header has one field fewer than the rows: the first column is the probe id
    names = ["probe"] + hdr
    M = pd.read_csv(epic, sep="\t", skiprows=1, header=None, names=names, index_col=0,
                    dtype={c: np.float32 for c in hdr})
    M.index = M.index.astype(str).str.strip('"')

    meta = pd.read_csv(a.meta)
    meta["sentrix"] = meta["title"].str.extract(r"\[(\d{9,12}_R\d{2}C\d{2})\]")[0]
    meta = meta.set_index("sentrix")
    cols = [c for c in M.columns if c in meta.index]
    M = M[cols]
    M = M[~np.isnan(M.values).any(1)]
    probes = M.index.values
    X = M.values.astype(np.float32)
    shared = set(ids450) & set(probes)

    ann = soft_platform_table(os.path.join(d, "GSE142512_family.soft.gz"), "GPL21145").set_index("ID").reindex(probes)
    chr_ = ann.CHR.astype(str).str.replace(".0", "", regex=False)
    auto = chr_.isin([str(i) for i in range(1, 23)]).values & ann.MAPINFO.notna().values
    is_cg = pd.Series(probes).str.startswith("cg").values
    n = X.shape[1]; minside = int(np.ceil(0.05 * n))
    gap = np.zeros(len(probes), bool)
    for s in range(0, len(probes), 50000):
        B = 2 ** X[s:s + 50000].astype(np.float64); B = np.sort(B / (1 + B), axis=1)
        gap[s:s + 50000] = (np.diff(B, axis=1)[:, minside - 1:n - minside] >= 0.05).any(1)
    in_sh = np.array([q in shared for q in probes])
    qc = auto & is_cg & ~gap

    np.save(os.path.join(d, "epic_M.npy"), X)
    pd.Series(probes, name="probe").to_csv(os.path.join(d, "epic_probes.csv"), index=False)
    pd.Series(sorted(shared)).to_csv(os.path.join(d, "probes_shared.txt"), index=False, header=False)
    meta.loc[cols].to_csv(os.path.join(d, "epic_meta.csv"))
    pd.DataFrame(dict(probe=probes, chr=chr_.values, pos=ann.MAPINFO.values, autosomal_cg=auto & is_cg,
                      gap_flag=gap, shared=in_sh, qc_pass=qc)).to_csv(os.path.join(d, "probe_qc.csv.gz"), index=False)
    ref = pd.read_csv(a.epidish_ref, index_col=0)
    idx = pd.Series(np.arange(len(probes)), index=probes)
    have = [q for q in ref.index if q in idx.index]
    B = 2 ** X[idx[have].values].astype(np.float64)
    pd.DataFrame(B / (1 + B), index=have, columns=cols).to_csv(os.path.join(d, "beta_refprobes.csv"))
    print(f"EPIC samples {len(cols)}, complete probes {len(probes)}, shared {len(shared)}")
    print(f"QC pass: native {qc.sum()}, harmonised {(qc & in_sh).sum()}; gap-flagged {gap.sum()}")
    print(f"EpiDISH reference CpGs present: {len(have)} of {len(ref)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
