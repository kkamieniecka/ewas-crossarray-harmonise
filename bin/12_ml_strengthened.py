#!/usr/bin/env python3
"""
12_ml_strengthened.py -- the stage-11 question (does cross-array harmonisation
preserve predictive signal?) with feature extraction and selection made
defensible. Stage 11 is kept unchanged as the original analysis; this stage is
the primary one.

What changes relative to stage 11, and why
  1. Probe QC is identical on both panels: autosomal cg probes with a genomic
     position (GPL21145), and a gap-hunting filter (Andrews et al. 2016 logic:
     a gap >= 0.05 in sorted beta with >= 5% of samples either side) for
     SNP-driven and cross-hybridising probes. Stage 11 used every deposited probe.
  2. Confounders are removed INSIDE each training fold: every probe is
     regressed on age, sex and six EpiDISH blood-cell fractions (neutrophils as
     reference) in the training samples only, and the same coefficients are
     applied to the held-out samples.
  3. Selection is per participant, not per blood draw: residuals are averaged
     over each participant's visits before ranking, so a participant with four
     visits does not count four times. Ranking uses a moderated t-statistic
     (limma-style empirical-Bayes variance, bin/ewasml.py _moderate_variance).
  4. A second feature set is extracted with the thesis's own method:
     co-methylation clusters (adjacent probes within 1,000 bp whose
     within-participant residuals correlate at rho >= 0.30; the rule of
     bin/ewasml.py comethylation_clusters), built in each training fold, each
     cluster summarised by its mean residual.
  5. The two panels compete on equal terms (same QC, same k grid), and a random
     half of the native panel separates "fewer probes" from "which probes".
  6. Uncertainty: repeated grouped CV, a participant bootstrap of the AUC and of
     the paired native-minus-harmonised difference, a participant-level label
     permutation null, and Kuncheva stability of the top-1,000 features.

Leakage guards (asserted, not assumed): train and test participants are
disjoint in every outer and inner split; covariate fits, ranking and
clustering receive training indices only.
"""
from __future__ import annotations

import argparse, json, os, sys, time, warnings
from datetime import date

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ewasml import _moderate_variance  # noqa: E402

K_GRID = [100, 500, 1000, 5000]
C_GRID = [0.01, 0.1, 1.0]
CELLS = ["B", "NK", "CD4T", "CD8T", "Mono", "Eosino"]  # Neutro = reference


# ----------------------------------------------------------------- data
def load(data_dir, cell_file, panel, seed):
    X = np.load(os.path.join(data_dir, "epic_M.npy"), mmap_mode="r")
    qc = pd.read_csv(os.path.join(data_dir, "probe_qc.csv.gz"), dtype={"chr": str}, low_memory=False)
    meta = pd.read_csv(os.path.join(data_dir, "epic_meta.csv"), index_col=0)
    cells = pd.read_csv(cell_file, index_col=0).loc[meta.index]
    if panel == "native":
        keep = qc.qc_pass.values
    elif panel == "harmonised":
        keep = (qc.qc_pass & qc.shared).values
    elif panel == "native_random_half":
        pool = np.flatnonzero(qc.qc_pass.values)
        n = int((qc.qc_pass & qc.shared).sum())
        keep = np.zeros(len(qc), bool)
        keep[np.random.default_rng(seed + 1000).choice(pool, n, replace=False)] = True
    else:
        raise ValueError(panel)
    idx = np.flatnonzero(keep)
    q = qc.iloc[idx]
    order = np.lexsort((q.pos.values, q.chr.astype(int).values))
    idx, q = idx[order], q.iloc[order]
    M = np.ascontiguousarray(X[idx].T, dtype=np.float32)          # samples x probes
    y = (meta["t1d status"].values == "T1D case").astype(int)
    g = meta["subject id"].astype(str).values
    sex = (meta["Sex"].values == "Male").astype(float)
    age = pd.to_numeric(meta["age"], errors="coerce").values
    Z = np.column_stack([age, sex, cells[CELLS].values]).astype(np.float64)
    return M, y, g, Z, q.chr.astype(int).values, q.pos.values.astype(np.int64), q.probe.values


# ----------------------------------------------------------------- features
def residualise(M, Z, tr):
    """OLS of every probe on [1, Z] fitted on training rows; applied to all rows."""
    Zs = (Z - Z[tr].mean(0)) / Z[tr].std(0)
    D = np.column_stack([np.ones(len(Z)), Zs])
    P = np.linalg.pinv(D[tr]).astype(np.float32)               # (p x n_tr), normal-equation solve
    coef = P @ M[tr]
    return M - D.astype(np.float32) @ coef


def _avg_matrix(groups):
    """Indicator matrix (n_groups x n_rows) whose product averages rows by group."""
    u, inv = np.unique(groups, return_inverse=True)
    A = np.zeros((len(u), len(groups)), np.float32)
    A[inv, np.arange(len(groups))] = 1.0
    return A / A.sum(1, keepdims=True), inv


def participant_means(R, g, y, rows):
    A, inv = _avg_matrix(g[rows])
    S = (A @ R[rows]).astype(np.float64)
    yu = np.zeros(A.shape[0], int); yu[inv] = y[rows]
    return S, yu


def moderated_t(R, g, y, rows):
    """Two-group moderated t on participant means (one value per participant)."""
    S, yu = participant_means(R, g, y, rows)
    return t_from_means(S, yu)


def t_from_means(S, yu):
    a, b = S[yu == 1], S[yu == 0]
    n1, n0 = len(a), len(b)
    df = n1 + n0 - 2
    s2 = (((a - a.mean(0)) ** 2).sum(0) + ((b - b.mean(0)) ** 2).sum(0)) / df
    s2p = _moderate_variance(s2, df)
    return (a.mean(0) - b.mean(0)) / np.sqrt(s2p * (1 / n1 + 1 / n0))


def clusters(R, g, chrom, pos, rows, max_gap=1000, rho_min=0.30):
    """Co-methylation clusters from within-participant residuals of training rows.
    Same rule as ewasml.comethylation_clusters (union of adjacent probes only,
    hence contiguous runs), vectorised. Returns a cluster id per probe, -1 = none."""
    W = R[rows]
    A, inv = _avg_matrix(g[rows])
    W = W - (A @ W)[inv]
    W -= W.mean(0)
    nrm = np.sqrt((W ** 2).sum(0)); nrm[nrm == 0] = np.inf
    W /= nrm
    link = (chrom[1:] == chrom[:-1]) & (np.diff(pos) <= max_gap) & ((W[:, 1:] * W[:, :-1]).sum(0) >= rho_min)
    run = np.concatenate([[0], np.cumsum(~link)])                 # run id per probe
    size = np.bincount(run)
    cid = np.where(size[run] >= 2, run, -1)
    keep = np.unique(cid[cid >= 0])
    remap = -np.ones(run.max() + 1, int); remap[keep] = np.arange(len(keep))
    return np.where(cid >= 0, remap[np.maximum(cid, 0)], -1)


def cluster_means(R, cid):
    from scipy.sparse import csr_matrix
    ok = np.flatnonzero(cid >= 0)
    n = cid[ok].max() + 1
    cnt = np.bincount(cid[ok], minlength=n).astype(np.float32)
    A = csr_matrix((1.0 / cnt[cid[ok]], (ok, cid[ok])), shape=(R.shape[1], n), dtype=np.float32)
    return np.asarray((A.T @ R.T).T, dtype=np.float32)


# ----------------------------------------------------------------- models
def make(model, C, seed):
    if model == "l2":
        return LogisticRegression(penalty="l2", C=C, solver="liblinear", max_iter=5000)
    if model == "enet":
        # tol 1e-3 (sklearn default 1e-4): saga at 1e-4 took up to 26 s per fit at
        # k = 5,000 on this machine; non-convergence is still counted per fit
        return LogisticRegression(penalty="elasticnet", l1_ratio=0.5, C=C, solver="saga",
                                  max_iter=2000, tol=1e-3, random_state=seed)
    if model == "rf":
        return RandomForestClassifier(n_estimators=500, min_samples_leaf=2, max_features="sqrt",
                                      random_state=seed, n_jobs=1)
    raise ValueError(model)


def auc(p, y):
    r = pd.Series(p).rank().values
    n1 = y.sum(); n0 = len(y) - n1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def per_participant(p, y, g):
    df = pd.DataFrame(dict(g=g, y=y, p=p)).groupby("g").agg(y=("y", "first"), p=("p", "mean"))
    return df


CONV = {"n_fits": 0, "not_converged": 0}


def fit_predict(Ftr, ytr, Fte, model, C, seed):
    sc = StandardScaler().fit(Ftr)
    clf = make(model, C, seed)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always", ConvergenceWarning)
        clf.fit(sc.transform(Ftr), ytr)
    CONV["n_fits"] += 1
    CONV["not_converged"] += int(any(issubclass(x.category, ConvergenceWarning) for x in w))
    return clf.predict_proba(sc.transform(Fte))[:, 1]


def features(M, Z, g, y, chrom, pos, tr, kind):
    """Everything label- or data-dependent is fitted on rows `tr` only."""
    R = residualise(M, Z, tr)
    if kind == "cluster":
        cid = clusters(R, g, chrom, pos, tr)
        R = cluster_means(R, cid)
    t = moderated_t(R, g, y, tr)
    return R, np.argsort(-np.abs(t))


def nested(M, y, g, Z, chrom, pos, kind, model, folds_seed, inner_k=4, outer_k=5,
           record_sets=None):
    grid_C = C_GRID if model != "rf" else [None]
    oof = np.full(len(y), np.nan)
    chosen = []
    outer = GroupKFold(n_splits=outer_k, shuffle=True, random_state=folds_seed)
    for tr, te in outer.split(M, y, g):
        assert not set(g[tr]) & set(g[te])
        scores = {(k, C): [] for k in K_GRID for C in grid_C}
        inner = GroupKFold(n_splits=inner_k, shuffle=True, random_state=folds_seed + 1)
        for itr_, iva_ in inner.split(tr, y[tr], g[tr]):
            itr, iva = tr[itr_], tr[iva_]
            assert not set(g[itr]) & set(g[iva]) and not set(g[itr]) & set(g[te])
            R, rank = features(M, Z, g, y, chrom, pos, itr, kind)
            for k in K_GRID:
                cols = rank[:k]
                for C in grid_C:
                    p = fit_predict(R[itr][:, cols], y[itr], R[iva][:, cols], model, C, folds_seed)
                    d = per_participant(p, y[iva], g[iva])
                    scores[(k, C)].append(auc(d.p.values, d.y.values))
        (k, C) = max(scores, key=lambda key: np.mean(scores[key]))
        R, rank = features(M, Z, g, y, chrom, pos, tr, kind)
        cols = rank[:k]
        oof[te] = fit_predict(R[tr][:, cols], y[tr], R[te][:, cols], model, C, folds_seed)
        chosen.append(dict(k=int(k), C=C))
        if record_sets is not None:
            record_sets.append(rank[:1000].copy())
    return oof, chosen


def label_free(M, Z, g, chrom, pos, rows, kind):
    """The part of `features` that does not depend on labels: residuals (or
    cluster means), fitted on `rows` only."""
    R = residualise(M, Z, rows)
    if kind == "cluster":
        R = cluster_means(R, clusters(R, g, chrom, pos, rows))
    return R


def fast_null(M, Y, g, Z, chrom, pos, kind, model, folds_seed, ck_file, inner_k=4, outer_k=5):
    """Label-permutation null for `nested`, with identical results. Folds depend
    on participants only, and residualisation, participant averaging and
    clustering do not depend on labels, so each of the 25 training sets is
    processed once and every permutation (rows of Y) reuses it. Checkpointed
    after each outer fold."""
    P, n = Y.shape
    grid_C = C_GRID if model != "rf" else [None]
    keys = [(k, C) for k in K_GRID for C in grid_C]
    oof = np.full((P, n), np.nan); done = 0
    if os.path.exists(ck_file):
        z = np.load(ck_file)
        if z["oof"].shape == oof.shape:
            oof, done = z["oof"], int(z["done"])
    outer = list(GroupKFold(n_splits=outer_k, shuffle=True, random_state=folds_seed).split(M, Y[0], g))
    for o, (tr, te) in enumerate(outer):
        if o < done:
            continue
        assert not set(g[tr]) & set(g[te])
        sc = np.zeros((P, len(keys), inner_k))
        inner = GroupKFold(n_splits=inner_k, shuffle=True, random_state=folds_seed + 1)
        for j, (itr_, iva_) in enumerate(inner.split(tr, Y[0][tr], g[tr])):
            itr, iva = tr[itr_], tr[iva_]
            assert not set(g[itr]) & set(g[iva]) and not set(g[itr]) & set(g[te])
            R = label_free(M, Z, g, chrom, pos, itr, kind)
            A, inv = _avg_matrix(g[itr]); S = (A @ R[itr]).astype(np.float64)
            for p in range(P):
                yu = np.zeros(A.shape[0], int); yu[inv] = Y[p][itr]
                rank = np.argsort(-np.abs(t_from_means(S, yu)))
                for kk, (k, C) in enumerate(keys):
                    cols = rank[:k]
                    pr = fit_predict(R[itr][:, cols], Y[p][itr], R[iva][:, cols], model, C, folds_seed)
                    d = per_participant(pr, Y[p][iva], g[iva])
                    sc[p, kk, j] = auc(d.p.values, d.y.values)
        R = label_free(M, Z, g, chrom, pos, tr, kind)
        A, inv = _avg_matrix(g[tr]); S = (A @ R[tr]).astype(np.float64)
        for p in range(P):
            # same tie-break as nested(): max() returns the first key with the top mean
            k, C = keys[int(np.argmax(sc[p].mean(1)))]
            yu = np.zeros(A.shape[0], int); yu[inv] = Y[p][tr]
            cols = np.argsort(-np.abs(t_from_means(S, yu)))[:k]
            oof[p, te] = fit_predict(R[tr][:, cols], Y[p][tr], R[te][:, cols], model, C, folds_seed)
        np.savez(ck_file + ".tmp.npz", oof=oof, done=o + 1); os.replace(ck_file + ".tmp.npz", ck_file)
        print(f"    null: outer fold {o+1}/{outer_k} done for {P} permutations", flush=True)
    return oof


def covariate_baseline(y, g, Z, folds_seed, outer_k=5):
    oof = np.full(len(y), np.nan)
    for tr, te in GroupKFold(n_splits=outer_k, shuffle=True, random_state=folds_seed).split(Z, y, g):
        oof[te] = fit_predict(Z[tr], y[tr], Z[te], "l2", 1.0, folds_seed)
    return oof


def kuncheva(sets, n_total):
    k = len(sets[0]); vals = []
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            r = len(np.intersect1d(sets[i], sets[j]))
            vals.append((r * n_total - k * k) / (k * (n_total - k)))
    return float(np.mean(vals))


# ----------------------------------------------------------------- main
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-dir", required=True)
    p.add_argument("--cells", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--panel", choices=["native", "harmonised", "native_random_half", "covariates"], required=True)
    p.add_argument("--kind", choices=["cpg", "cluster"], default="cpg")
    p.add_argument("--model", choices=["l2", "enet", "rf"], default="l2")
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("--n-perm", type=int, default=20)
    p.add_argument("--seed", type=int, default=1)
    a = p.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    t0 = time.time()
    panel_for_load = "harmonised" if a.panel == "covariates" else a.panel
    M, y, g, Z, chrom, pos, probes = load(a.data_dir, a.cells, panel_for_load, a.seed)
    arm = "covariates_only" if a.panel == "covariates" else f"{a.panel}|{a.kind}|{a.model}"
    tag = arm.replace("|", "__")
    print(f"[{time.time()-t0:6.0f}s] {arm}: {M.shape[0]} samples, {len(set(g))} participants, "
          f"{M.shape[1]} probes", flush=True)

    # Checkpoints: each finished repeat and permutation is written at once, so a
    # stopped run resumes where it left off. Every repeat and permutation has its
    # own seed, so a resumed run gives exactly what an uninterrupted one would.
    ck = os.path.join(a.out_dir, "checkpoints"); os.makedirs(ck, exist_ok=True)
    oofs, chosen, sets = [], [], []
    for r in range(a.repeats):
        f = os.path.join(ck, f"{tag}__repeat{r+1}.npz")
        if os.path.exists(f):
            z = np.load(f, allow_pickle=False)
            o, c = z["oof"], json.loads(str(z["chosen"])); sets.extend(list(z["sets"]))
        else:
            fs = a.seed + 100 * r
            rs = []
            if a.panel == "covariates":
                o = covariate_baseline(y, g, Z, fs); c = []
            else:
                o, c = nested(M, y, g, Z, chrom, pos, a.kind, a.model, fs, record_sets=rs)
            sets.extend(rs)
            np.savez(f + ".tmp.npz", oof=o, chosen=json.dumps(c, default=str),
                     sets=np.array(rs) if rs else np.zeros((0, 1000), int))
            os.replace(f + ".tmp.npz", f)
        oofs.append(o); chosen.append(c)
        d = per_participant(o, y, g)
        print(f"[{time.time()-t0:6.0f}s]   repeat {r+1}: participant AUC {auc(d.p.values, d.y.values):.3f}", flush=True)

    O = np.vstack(oofs)
    pp = per_participant(O.mean(0), y, g)
    aucs = [auc(per_participant(o, y, g).p.values, per_participant(o, y, g).y.values) for o in oofs]
    lab = pd.Series(y, index=g).groupby(level=0).first()
    # permutation i shuffles participant labels with its own seed [seed, 7, i]
    Y = np.array([pd.Series(np.random.default_rng([a.seed, 7, i]).permutation(lab.values),
                            index=lab.index).loc[g].values for i in range(a.n_perm)]).reshape(a.n_perm, len(y))
    null = []
    if a.n_perm and a.panel == "covariates":
        for yp in Y:
            d = per_participant(covariate_baseline(yp, g, Z, a.seed), yp, g)
            null.append(auc(d.p.values, d.y.values))
    elif a.n_perm:
        O_null = fast_null(M, Y, g, Z, chrom, pos, a.kind, a.model, a.seed,
                           os.path.join(ck, f"{tag}__null{a.n_perm}.npz"))
        for yp, o in zip(Y, O_null):
            d = per_participant(o, yp, g)
            null.append(auc(d.p.values, d.y.values))
    obs = aucs[0]  # permutations use repeat-1 folds, so compare like with like
    p_perm = float((np.sum(np.array(null) >= obs) + 1) / (len(null) + 1)) if null else np.nan

    stab = np.nan
    if sets:
        n_feat = M.shape[1] if a.kind == "cpg" else None
        if n_feat is None:  # cluster ids differ per fold; stability on cluster count is not comparable
            stab = np.nan
        else:
            stab = kuncheva(sets, n_feat)
            freq = pd.Series(np.concatenate(sets)).value_counts()
            pd.DataFrame(dict(probe=probes[freq.index.values], chr=chrom[freq.index.values],
                              pos=pos[freq.index.values], n_folds_in_top1000=freq.values,
                              of_folds=len(sets))).head(200).to_csv(
                os.path.join(a.out_dir, f"recurring_features__{tag}.csv"), index=False)

    pp.to_csv(os.path.join(a.out_dir, f"oof_participant__{tag}.csv"))
    pd.DataFrame(O.T, columns=[f"repeat{r+1}" for r in range(len(oofs))]).assign(
        participant=g, y=y).to_csv(os.path.join(a.out_dir, f"oof_sample__{tag}.csv.gz"), index=False)
    res = dict(arm=arm, panel=a.panel, features=a.kind if a.panel != "covariates" else "age+sex+cells",
               model=a.model if a.panel != "covariates" else "l2", n_probes=int(M.shape[1]),
               n_participants=int(len(pp)), auc_repeats=aucs, auc_mean=float(np.mean(aucs)),
               auc_sd=float(np.std(aucs, ddof=1)) if len(aucs) > 1 else np.nan,
               auc_repeat_averaged=auc(pp.p.values, pp.y.values),
               n_perm=len(null), null_median=float(np.median(null)) if null else np.nan,
               null_q95=float(np.quantile(null, .95)) if null else np.nan, p_permutation=p_perm,
               kuncheva_top1000=stab, chosen=chosen, convergence=dict(CONV),
               seconds=round(time.time() - t0))
    json.dump(res, open(os.path.join(a.out_dir, f"arm__{tag}.json"), "w"), indent=1, default=str)
    json.dump(null, open(os.path.join(a.out_dir, f"null__{tag}.json"), "w"))
    print(json.dumps({k: v for k, v in res.items() if k not in ("chosen",)}, default=str), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
