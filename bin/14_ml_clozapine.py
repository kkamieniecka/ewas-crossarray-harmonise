#!/usr/bin/env python3
"""
14_ml_clozapine.py -- the stage-12 machine-learning design applied to the
clozapine cohort (GSE237561), where no clinical outcome is deposited.

Targets (what is predicted)
  exposure  pre-clozapine (day 0) versus on-clozapine samples       [primary]
  days      days on clozapine, 0 to 270                              [secondary]
Neither is treatment response: GSE237561 deposits no response, PANSS or dose.

Design: every participant is their own control, as in the thesis analysis.
  1. Features are centred on each participant's own mean over all of their
     samples (label-free; uses no diagnosis or day information), so
     between-person differences, array generation, site and sex drop out.
  2. adjust=cells: within-person changes in the six deposited blood-cell
     fractions (granulocytes as reference) and the smoking score are regressed
     out of every probe, fitted on training participants only. adjust=none
     keeps them. Clozapine itself shifts blood counts, so the two answer
     different questions: methylation beyond cell shifts, and the whole signal.
     Age is NOT adjusted: within a person, age rises exactly with time on
     clozapine, so the two cannot be separated.
  3. Ranking is per participant: exposure uses each participant's mean
     on-drug minus mean baseline residual (one value per person) and a
     moderated one-sample t; days uses the pooled within-person correlation.
  4. Nested grouped cross-validation (whole participants held out), repeated.
  5. Scoring is within person. exposure: of all (baseline, on-drug) pairs
     inside held-out participants, the share where the on-drug sample scores
     higher (a within-person AUC). days: Pearson r between per-person-centred
     predictions and per-person-centred days.
  6. Null: labels are permuted WITHIN participant (which sample is the
     baseline; which days go with which sample), the full nested procedure
     rerun. Label-free steps are computed once per training set and reused
     (the fast_null construction of stage 12).
"""
from __future__ import annotations

import argparse, importlib, json, os, sys, time, warnings
from datetime import date

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
s12 = importlib.import_module("12_ml_strengthened")
from ewasml import _moderate_variance  # noqa: E402

K_GRID = [100, 500, 1000, 5000]
C_GRID = [0.01, 0.1, 1.0]
A_GRID = [1.0, 100.0, 10000.0]          # ridge alphas for the days target
CELLS = ["cd8t", "cd4t", "bcell", "mono", "nk", "smokingscore"]  # gran = reference
CONV = {"n_fits": 0, "not_converged": 0}


def centre(X, g):
    A, inv = s12._avg_matrix(g)
    return (X - (A @ X)[inv]).astype(np.float32)


def load(d):
    M = np.load(os.path.join(d, "M.npy")).T.astype(np.float32)       # samples x probes
    meta = pd.read_csv(os.path.join(d, "meta.csv"), index_col=0, dtype={"participant_id": str})
    pr = pd.read_csv(os.path.join(d, "probes.csv"))
    order = np.lexsort((pr.pos.values, pr.chr.values))
    M, pr = M[:, order], pr.iloc[order]
    g = meta.participant_id.values
    days = meta["days.on.clozapine"].astype(float).values
    Zc = centre(meta[CELLS].astype(float).values.astype(np.float32), g).astype(np.float64)
    return centre(M, g), g, days, Zc, pr.chr.values, pr.pos.values.astype(np.int64), pr.probe.values


def label_free(Mc, Zc, g, chrom, pos, rows, adjust, kind):
    R = centre(s12.residualise(Mc, Zc, rows), g) if adjust == "cells" else Mc
    if kind == "cluster":
        R = s12.cluster_means(R, s12.clusters(R, g, chrom, pos, rows))
    return R


def rank_exposure(R, g, y, rows):
    """Moderated one-sample t of per-participant (on-drug mean - baseline mean)."""
    diffs = []
    for p in np.unique(g[rows]):
        ri = rows[g[rows] == p]
        on, off = ri[y[ri] == 1], ri[y[ri] == 0]
        if len(on) and len(off):
            diffs.append(R[on].mean(0) - R[off].mean(0))
    Dm = np.asarray(diffs, np.float64); n = len(Dm)
    s2 = Dm.var(0, ddof=1)
    return np.argsort(-np.abs(Dm.mean(0) / np.sqrt(_moderate_variance(s2, n - 1) / n)))


def rank_days(R, g, t, rows):
    tc = centre(t[rows][:, None].astype(np.float32), g[rows])[:, 0].astype(np.float64)
    Rr = R[rows].astype(np.float64)                                   # already person-centred
    num = tc @ Rr
    den = np.sqrt((tc ** 2).sum() * (Rr ** 2).sum(0)); den[den == 0] = np.inf
    return np.argsort(-np.abs(num / den))


def within_auc(score, y, g):
    """Share of (baseline, on-drug) pairs within the same participant ranked correctly."""
    num = den = 0.0
    for p in np.unique(g):
        i = g == p
        on, off = score[i][y[i] == 1], score[i][y[i] == 0]
        if len(on) and len(off):
            c = on[:, None] - off[None, :]
            num += (c > 0).sum() + 0.5 * (c == 0).sum(); den += c.size
    return num / den if den else np.nan


def within_r(pred, t, g):
    pc = centre(pred[:, None].astype(np.float32), g)[:, 0]; tc = centre(t[:, None].astype(np.float32), g)[:, 0]
    if pc.std() == 0 or tc.std() == 0:
        return 0.0
    return float(np.corrcoef(pc, tc)[0, 1])


def fit_predict(Ftr, ytr, Fte, target, model, hp, seed):
    if target == "exposure":
        return s12.fit_predict(Ftr, ytr, Fte, model, hp, seed)
    sc = StandardScaler().fit(Ftr)
    return Ridge(alpha=hp).fit(sc.transform(Ftr), ytr).predict(sc.transform(Fte))


def score(pred, lab, g, target):
    return within_auc(pred, lab, g) if target == "exposure" else within_r(pred, lab, g)


def nested_many(Mc, Zc, g, chrom, pos, LAB, target, adjust, kind, model, seed, ck_file=None,
                inner_k=4, outer_k=5, record_sets=None, covariates_only=False):
    """Nested grouped CV for every label vector in LAB (rows), sharing the label-free
    work across them. LAB[0] is the observed labels when called for the observed run."""
    P, n = LAB.shape
    hps = (C_GRID if model != "rf" else [None]) if target == "exposure" else A_GRID
    kg = [None] if covariates_only else K_GRID
    keys = [(k, h) for k in kg for h in hps]
    oof = np.full((P, n), np.nan); done = 0
    if ck_file and os.path.exists(ck_file):
        z = np.load(ck_file)
        if z["oof"].shape == oof.shape:
            oof, done = z["oof"], int(z["done"])
    outer = list(GroupKFold(n_splits=outer_k, shuffle=True, random_state=seed).split(Mc, LAB[0], g))
    for o, (tr, te) in enumerate(outer):
        if o < done:
            continue
        assert not set(g[tr]) & set(g[te])
        sc = np.zeros((P, len(keys), inner_k))
        inner = GroupKFold(n_splits=inner_k, shuffle=True, random_state=seed + 1)
        for j, (a_, b_) in enumerate(inner.split(tr, LAB[0][tr], g[tr])):
            itr, iva = tr[a_], tr[b_]
            assert not set(g[itr]) & set(g[iva]) and not set(g[itr]) & set(g[te])
            R = Zc if covariates_only else label_free(Mc, Zc, g, chrom, pos, itr, adjust, kind)
            for p in range(P):
                y = LAB[p]
                rank = None if covariates_only else (rank_exposure(R, g, y, itr) if target == "exposure" else rank_days(R, g, y, itr))
                for kk, (k, h) in enumerate(keys):
                    cols = slice(None) if covariates_only else rank[:k]
                    pr = fit_predict(R[itr][:, cols], y[itr], R[iva][:, cols], target, model, h, seed)
                    sc[p, kk, j] = score(pr, y[iva], g[iva], target)
        R = Zc if covariates_only else label_free(Mc, Zc, g, chrom, pos, tr, adjust, kind)
        for p in range(P):
            y = LAB[p]
            k, h = keys[int(np.nanargmax(np.nanmean(sc[p], 1)))]
            if covariates_only:
                cols = slice(None)
            else:
                rank = rank_exposure(R, g, y, tr) if target == "exposure" else rank_days(R, g, y, tr)
                cols = rank[:k]
                if record_sets is not None and p == 0:
                    record_sets.append(rank[:1000].copy())
            oof[p, te] = fit_predict(R[tr][:, cols], y[tr], R[te][:, cols], target, model, h, seed)
        if ck_file:
            np.savez(ck_file + ".tmp.npz", oof=oof, done=o + 1); os.replace(ck_file + ".tmp.npz", ck_file)
    return oof


def permute_within(lab, g, rng):
    out = lab.copy()
    for p in np.unique(g):
        i = np.flatnonzero(g == p)
        out[i] = lab[i][rng.permutation(len(i))]
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--target", choices=["exposure", "days"], required=True)
    ap.add_argument("--adjust", choices=["cells", "none"], default="cells")
    ap.add_argument("--kind", choices=["cpg", "cluster", "covariates"], default="cpg")
    ap.add_argument("--model", choices=["l2", "enet", "rf", "ridge"], default="l2")
    ap.add_argument("--repeats", type=int, default=5)
    ap.add_argument("--n-perm", type=int, default=20)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True); ck = os.path.join(a.out_dir, "checkpoints"); os.makedirs(ck, exist_ok=True)
    warnings.simplefilter("ignore", FutureWarning)
    t0 = time.time()
    Mc, g, days, Zc, chrom, pos, probes = load(a.data_dir)
    lab = (days > 0).astype(int) if a.target == "exposure" else days.astype(float)
    cov = a.kind == "covariates"
    tag = f"{a.target}__{'covariates' if cov else a.adjust}__{a.kind}__{a.model}"
    print(f"[{time.time()-t0:6.0f}s] {tag}: {Mc.shape[0]} samples, {len(set(g))} participants, {Mc.shape[1]} probes", flush=True)

    reps, sets = [], []
    for r in range(a.repeats):
        f = os.path.join(ck, f"{tag}__repeat{r+1}.npz")
        if os.path.exists(f):
            z = np.load(f); o = z["oof"]; sets.extend(list(z["sets"]))
        else:
            rs = []
            o = nested_many(Mc, Zc, g, chrom, pos, lab[None, :], a.target, a.adjust, a.kind, a.model,
                            a.seed + 100 * r, record_sets=rs, covariates_only=cov)[0]
            sets.extend(rs)
            np.savez(f + ".tmp.npz", oof=o, sets=np.array(rs) if rs else np.zeros((0, 1000), int)); os.replace(f + ".tmp.npz", f)
        reps.append(o)
        print(f"[{time.time()-t0:6.0f}s]   repeat {r+1}: {score(o, lab, g, a.target):.3f}", flush=True)
    O = np.vstack(reps); avg = O.mean(0)
    rep_scores = [score(o, lab, g, a.target) for o in O]
    obs_avg = score(avg, lab, g, a.target)

    null = []
    if a.n_perm:
        LAB = np.vstack([permute_within(lab, g, np.random.default_rng([a.seed, 7, i])) for i in range(a.n_perm)])
        NO = nested_many(Mc, Zc, g, chrom, pos, LAB, a.target, a.adjust, a.kind, a.model, a.seed,
                         ck_file=os.path.join(ck, f"{tag}__null{a.n_perm}.npz"), covariates_only=cov)
        null = [score(o, l, g, a.target) for o, l in zip(NO, LAB)]
    null = np.array(null)
    p_rep1 = float((np.sum(null >= rep_scores[0]) + 1) / (len(null) + 1)) if len(null) else np.nan
    p_mean = float((np.sum(null >= np.mean(rep_scores)) + 1) / (len(null) + 1)) if len(null) else np.nan

    # participant bootstrap of the repeat-averaged score
    rng = np.random.default_rng(a.seed); parts = np.unique(g); boot = []
    for _ in range(2000):
        pick = rng.choice(parts, len(parts), replace=True)
        idx = np.concatenate([np.flatnonzero(g == p) for p in pick])
        gb = np.concatenate([np.full((g == p).sum(), f"{p}_{i}") for i, p in enumerate(pick)])
        boot.append(score(avg[idx], lab[idx], gb, a.target))
    boot = np.array(boot)
    stab = s12.kuncheva(sets, Mc.shape[1]) if sets and a.kind == "cpg" else np.nan
    if sets and a.kind == "cpg":
        fq = pd.Series(np.concatenate(sets)).value_counts()
        pd.DataFrame(dict(probe=probes[fq.index.values], chr=chrom[fq.index.values], pos=pos[fq.index.values],
                          n_folds_in_top1000=fq.values, of_folds=len(sets))).head(200).to_csv(
            os.path.join(a.out_dir, f"recurring_features__{tag}.csv"), index=False)
    pd.DataFrame(O.T, columns=[f"repeat{r+1}" for r in range(len(O))]).assign(
        participant=g, label=lab).to_csv(os.path.join(a.out_dir, f"oof_sample__{tag}.csv.gz"), index=False)
    res = dict(arm=tag, target=a.target, adjust="covariates only" if cov else a.adjust, features=a.kind,
               model=a.model, n_probes=0 if cov else int(Mc.shape[1]), n_samples=int(len(g)),
               n_participants=int(len(parts)), metric="within-person AUC" if a.target == "exposure" else "within-person r",
               score_repeats=rep_scores, score_mean=float(np.mean(rep_scores)), score_sd=float(np.std(rep_scores, ddof=1)),
               score_repeat_averaged=obs_avg, ci95_low=float(np.nanquantile(boot, .025)), ci95_high=float(np.nanquantile(boot, .975)),
               n_perm=int(len(null)), null_median=float(np.median(null)) if len(null) else np.nan,
               null_q95=float(np.quantile(null, .95)) if len(null) else np.nan,
               p_repeat1=p_rep1, p_repeat_mean_conservative=p_mean, kuncheva_top1000=stab,
               convergence=dict(s12.CONV), seconds=round(time.time() - t0), date=date.today().isoformat())
    json.dump(res, open(os.path.join(a.out_dir, f"arm__{tag}.json"), "w"), indent=1, default=str)
    json.dump(null.tolist(), open(os.path.join(a.out_dir, f"null__{tag}.json"), "w"))
    print(json.dumps({k: v for k, v in res.items() if k != "score_repeats"}, default=str), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
