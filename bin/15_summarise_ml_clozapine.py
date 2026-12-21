#!/usr/bin/env python3
"""
15_summarise_ml_clozapine.py -- tables for stage 14 (GSE237561).

Writes, in --dir:
  ml_clozapine_results.csv          one row per arm
  ml_clozapine_difference_ci.csv    paired participant-bootstrap of score
                                    differences between arms on the same people
Scores are within-person: AUC over (baseline, on-drug) pairs inside each
participant for the exposure target; Pearson r of per-person-centred
predictions against per-person-centred days for the days target.
"""
from __future__ import annotations

import argparse, glob, importlib, json, os, sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
s14 = importlib.import_module("14_ml_clozapine")

PAIRS = [("exposure__cells__cpg__l2", "exposure__covariates__covariates__l2", "methylation (cells adjusted) minus cells and smoking only"),
         ("exposure__none__cpg__l2", "exposure__covariates__covariates__l2", "methylation (unadjusted) minus cells and smoking only"),
         ("exposure__none__cpg__l2", "exposure__cells__cpg__l2", "unadjusted minus cells adjusted"),
         ("exposure__cells__cluster__l2", "exposure__cells__cpg__l2", "CpG clusters minus single CpGs"),
         ("exposure__cells__cpg__enet", "exposure__cells__cpg__l2", "elastic net minus L2"),
         ("exposure__cells__cpg__rf", "exposure__cells__cpg__l2", "random forest minus L2"),
         ("days__cells__cpg__ridge", "days__covariates__covariates__ridge", "days: methylation (cells adjusted) minus cells and smoking only"),
         ("days__none__cpg__ridge", "days__cells__cpg__ridge", "days: unadjusted minus cells adjusted")]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True)
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(argv)
    arms, preds = {}, {}
    for f in sorted(glob.glob(os.path.join(a.dir, "arm__*.json"))):
        t = os.path.basename(f)[5:-5]
        arms[t] = json.load(open(f))
        o = pd.read_csv(os.path.join(a.dir, f"oof_sample__{t}.csv.gz"), dtype={"participant": str})
        preds[t] = (o.filter(like="repeat").mean(1).values, o.label.values, o.participant.values)
    rows = []
    for t, r in arms.items():
        rows.append({k: r[k] for k in ["arm", "target", "adjust", "features", "model", "metric", "n_probes", "n_samples",
                                       "n_participants", "score_mean", "score_sd", "score_repeat_averaged", "ci95_low",
                                       "ci95_high", "n_perm", "null_median", "null_q95", "p_repeat1",
                                       "p_repeat_mean_conservative", "kuncheva_top1000"]}
                    | dict(score_repeat1=r["score_repeats"][0], fits=r["convergence"]["n_fits"],
                           fits_not_converged=r["convergence"]["not_converged"]))
    res = pd.DataFrame(rows).sort_values(["target", "arm"])
    res.to_csv(os.path.join(a.dir, "ml_clozapine_results.csv"), index=False)

    rng = np.random.default_rng(a.seed); drows = []
    for t1, t2, label in PAIRS:
        if t1 not in preds or t2 not in preds:
            continue
        p1, y, g = preds[t1]; p2, y2, g2 = preds[t2]
        assert (y == y2).all() and (g == g2).all()
        target = arms[t1]["target"]; parts = np.unique(g); d = []
        for _ in range(a.n_boot):
            pick = rng.choice(parts, len(parts), replace=True)
            idx = np.concatenate([np.flatnonzero(g == p) for p in pick])
            gb = np.concatenate([np.full((g == p).sum(), f"{p}_{i}") for i, p in enumerate(pick)])
            d.append(s14.score(p1[idx], y[idx], gb, target) - s14.score(p2[idx], y[idx], gb, target))
        d = np.array(d)
        drows.append(dict(comparison=label, arm_a=t1, arm_b=t2,
                          difference=s14.score(p1, y, g, target) - s14.score(p2, y, g, target),
                          ci95_low=float(np.nanquantile(d, .025)), ci95_high=float(np.nanquantile(d, .975)),
                          share_of_bootstraps_a_gt_b=float(np.nanmean(d > 0)), n_boot=a.n_boot))
    pd.DataFrame(drows).to_csv(os.path.join(a.dir, "ml_clozapine_difference_ci.csv"), index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(res.drop(columns=["metric", "n_samples", "n_participants"]).round(3).to_string(index=False))
        print(pd.DataFrame(drows).round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
