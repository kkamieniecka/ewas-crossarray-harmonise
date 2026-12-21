"""Matched permutation null for one arm and one cross-validation repetition.

The original runs computed the permutation null with the fold seed of
repetition 1 only (seed 1). Repetition r of the observed model used fold seed
1 + 100*(r-1). This script runs the same 100 within-participant (GSE237561)
or between-participant (GSE142512) permutations, generated exactly as in the
original scripts, through the full nested procedure with the fold seed of
repetition r, so that each permutation gets five repetitions like the
observed model. Checkpointed after each outer fold; rerunning resumes.

usage: 16_matched_null.py CACHE_DIR ARM REP     (ARM in clz_exposure clz_days t1d_native t1d_harmonised; REP in 2..5)
"""
import importlib, os, sys, time, warnings
import numpy as np, pandas as pd

warnings.simplefilter("ignore")
from pathlib import Path
REPO = str(Path(__file__).resolve().parents[1])
sys.path.insert(0, REPO + "/bin")
CACHE = sys.argv[1]  # holds gse237561/ and gse142512/ from bin/14_prepare and bin/12_prepare
OUT = REPO + "/results/ml_matched_null/checkpoints"
os.makedirs(OUT, exist_ok=True)
arm, rep = sys.argv[2], int(sys.argv[3])
seed = 1 + 100 * (rep - 1)
ck = f"{OUT}/{arm}__null100__rep{rep}.npz"
t0 = time.time()
print(f"[{time.strftime('%H:%M:%S')}] {arm} rep {rep} (fold seed {seed}) start", flush=True)

if arm.startswith("clz_"):
    m = importlib.import_module("14_ml_clozapine")
    Mc, g, days, Zc, chrom, pos, probes = m.load(CACHE + "/gse237561")
    target = "exposure" if arm == "clz_exposure" else "days"
    model = "l2" if target == "exposure" else "ridge"
    lab = (days > 0).astype(int) if target == "exposure" else days.astype(float)
    LAB = np.vstack([m.permute_within(lab, g, np.random.default_rng([1, 7, i])) for i in range(100)])
    m.nested_many(Mc, Zc, g, chrom, pos, LAB, target, "cells", "cpg", model, seed, ck_file=ck)
else:
    m = importlib.import_module("12_ml_strengthened")
    panel = arm.split("_", 1)[1]
    M, y, g, Z, chrom, pos, probes = m.load(CACHE + "/gse142512",
        REPO + "/results/GSE142512/ml_strengthened_cell_fractions_epidish.csv", panel, 1)
    lab = pd.Series(y, index=g).groupby(level=0).first()
    Y = np.array([pd.Series(np.random.default_rng([1, 7, i]).permutation(lab.values),
                            index=lab.index).loc[g].values for i in range(100)]).reshape(100, len(y))
    m.fast_null(M, Y, g, Z, chrom, pos, "cpg", "l2", seed, ck)

print(f"[{time.strftime('%H:%M:%S')}] {arm} rep {rep} done in {time.time()-t0:.0f} s", flush=True)
