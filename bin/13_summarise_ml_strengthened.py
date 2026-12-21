#!/usr/bin/env python3
"""
13_summarise_ml_strengthened.py -- tables for stage 12.

Reads the arm__*.json, null__*.json and oof_participant__*.csv files that
12_ml_strengthened.py writes and produces
  ml_strengthened_results.csv   one row per arm: AUC per repeat (mean, SD),
                                repeat-averaged AUC with a participant-bootstrap
                                95% CI, permutation null and p, stability
  ml_panel_difference_ci.csv    paired participant-bootstrap of the AUC
                                difference between arms on the same participants
  ml_feature_stability.csv      Kuncheva index of the top-1,000 features
The bootstrap resamples participants (the unit of replication) with
replacement, 2,000 times, and recomputes AUC from the repeat-averaged
out-of-fold participant predictions.
"""
from __future__ import annotations

import argparse, glob, json, os, sys

import numpy as np
import pandas as pd

ORDER = ["native__cpg__l2", "harmonised__cpg__l2", "native_random_half__cpg__l2",
         "native__cpg__enet", "harmonised__cpg__enet",
         "native__cluster__l2", "harmonised__cluster__l2",
         "native__cpg__rf", "harmonised__cpg__rf", "covariates_only"]
PAIRS = [("native__cpg__l2", "harmonised__cpg__l2", "primary: native minus harmonised (CpG, L2)"),
         ("native__cpg__l2", "native_random_half__cpg__l2", "native minus random half of native (CpG, L2)"),
         ("native_random_half__cpg__l2", "harmonised__cpg__l2", "random half minus harmonised (CpG, L2)"),
         ("native__cpg__enet", "harmonised__cpg__enet", "native minus harmonised (CpG, elastic net)"),
         ("native__cluster__l2", "harmonised__cluster__l2", "native minus harmonised (clusters, L2)"),
         ("native__cpg__rf", "harmonised__cpg__rf", "native minus harmonised (CpG, random forest)"),
         ("native__cpg__l2", "covariates_only", "native CpG L2 minus covariates only"),
         ("harmonised__cpg__l2", "covariates_only", "harmonised CpG L2 minus covariates only"),
         ("native__cluster__l2", "native__cpg__l2", "clusters minus single CpGs (native, L2)")]


def auc(p, y):
    r = pd.Series(p).rank().values
    n1 = y.sum(); n0 = len(y) - n1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True)
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(argv)

    arms, pp = {}, {}
    for f in glob.glob(os.path.join(a.dir, "arm__*.json")):
        tag = os.path.basename(f)[5:-5]
        arms[tag] = json.load(open(f))
        pp[tag] = pd.read_csv(os.path.join(a.dir, f"oof_participant__{tag}.csv"), index_col=0)
    tags = [t for t in ORDER if t in arms] + sorted(t for t in arms if t not in ORDER)
    parts = pp[tags[0]].index
    for t in tags:
        assert (pp[t].index == parts).all() and (pp[t].y.values == pp[tags[0]].y.values).all()
    y = pp[tags[0]].y.values
    rng = np.random.default_rng(a.seed)
    boot = []
    while len(boot) < a.n_boot:
        i = rng.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(i):
            boot.append(i)
    B = {t: np.array([auc(pp[t].p.values[i], y[i]) for i in boot]) for t in tags}

    rows = []
    for t in tags:
        r = arms[t]
        null = np.array(json.load(open(os.path.join(a.dir, f"null__{t}.json")))) if r["n_perm"] else np.array([])
        # p_repeat1: repeat 1 against the null, which is built on repeat 1's folds (exact like for like).
        # p_repeat_mean: the mean of the 5 repeat AUCs against the same single-split null. Averaging
        # narrows the null spread, so a single-split null is wider than the null of a 5-repeat mean,
        # and this p is conservative (an upper bound) for values above the null median.
        p_mean = float((np.sum(null >= r["auc_mean"]) + 1) / (len(null) + 1)) if len(null) else np.nan
        rows.append(dict(arm=t, panel=r["panel"], features=r["features"], model=r["model"],
                         n_probes=r["n_probes"] if r["panel"] != "covariates" else 0,
                         n_participants=r["n_participants"],
                         auc_repeat_mean=r["auc_mean"], auc_repeat_sd=r["auc_sd"],
                         auc_repeat_averaged=r["auc_repeat_averaged"],
                         ci95_low=float(np.quantile(B[t], .025)), ci95_high=float(np.quantile(B[t], .975)),
                         n_perm=r["n_perm"], null_median=r["null_median"], null_q95=r["null_q95"],
                         auc_repeat1=r["auc_repeats"][0], p_repeat1=r["p_permutation"],
                         p_repeat_mean_conservative=p_mean, kuncheva_top1000=r["kuncheva_top1000"],
                         k_chosen=";".join(str(c.get("k")) for rep in r["chosen"] for c in rep) if r["chosen"] and r["chosen"][0] else "",
                         fits=r["convergence"]["n_fits"], fits_not_converged=r["convergence"]["not_converged"]))
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(a.dir, "ml_strengthened_results.csv"), index=False)

    drows = []
    for t1, t2, label in PAIRS:
        if t1 in arms and t2 in arms:
            dB = B[t1] - B[t2]
            d = arms[t1]["auc_repeat_averaged"] - arms[t2]["auc_repeat_averaged"]
            drows.append(dict(comparison=label, arm_a=t1, arm_b=t2, auc_difference=d,
                              ci95_low=float(np.quantile(dB, .025)), ci95_high=float(np.quantile(dB, .975)),
                              share_of_bootstraps_a_gt_b=float((dB > 0).mean()), n_boot=a.n_boot))
    pd.DataFrame(drows).to_csv(os.path.join(a.dir, "ml_panel_difference_ci.csv"), index=False)
    res[["arm", "n_probes", "kuncheva_top1000"]].to_csv(os.path.join(a.dir, "ml_feature_stability.csv"), index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 30):
        print(res.drop(columns=["k_chosen"]).round(3).to_string(index=False))
        print(pd.DataFrame(drows).round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
