#!/usr/bin/env python3
"""
11_ml_panel_comparison.py -- does cross-array harmonisation preserve the
predictive signal in longitudinal methylation data?

Harmonisation is lossy: reducing 450K and EPIC to their shared probes discards
EPIC-only content and thins genomic coverage. Stages 04 and 05 show what that
costs REGION DETECTION. This stage asks what it costs a PREDICTOR, which is the
question a reader asks when a thesis claims the harmonised panel is fit to
analyse.

Design. One set of samples, two feature sets. EPIC samples are held fixed and
the classifier is trained twice: once on the full native EPIC panel, once on
the subset of those same probes that survive the 450K/EPIC intersection. Any
difference is attributable to the panel, because nothing else changes --
not the samples, not the labels, not the normalisation, not the folds.

Outcome: type 1 diabetes case/control (GSE142512), a documented clinical
outcome recorded per participant. GSE237561 carries no outcome labels at all,
which is why the question cannot be asked there.

Honesty constraints, all of which cost accuracy and none of which are optional:
  * whole participants are held out, never samples, so repeated visits from one
    person cannot appear on both sides of a split
  * feature selection runs INSIDE each training fold, never on the full data
  * hyperparameters are chosen by an inner split of the training folds only
  * a label permutation null is run, so a reported AUC can be read against what
    the same pipeline returns on shuffled labels
  * predictions are aggregated to the participant before scoring, because the
    clinical unit is the person, not the blood draw

Usage
  python 11_ml_panel_comparison.py --data-dir data/GSE142512 \
      --meta gse142512_samples.csv --out-dir results/GSE142512/ml [--n-perm 50]
"""
from __future__ import annotations

import argparse, json, os, sys, time
from datetime import date

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

K_GRID = [1_000, 5_000]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-dir", required=True)
    p.add_argument("--meta", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--n-perm", type=int, default=50)
    p.add_argument("--outer-folds", type=int, default=5)
    p.add_argument("--inner-folds", type=int, default=4)
    p.add_argument("--seed", type=int, default=1)
    return p.parse_args(argv)


def auc(pos, neg):
    allv = np.concatenate([pos, neg])
    r = pd.Series(allv).rank().values
    return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def models(seed):
    return {
        "penalised logistic (L2)": (Pipeline([("sel", SelectKBest(f_classif)), ("sc", StandardScaler()),
                                  ("clf", LogisticRegression(penalty="l2", solver="lbfgs",
                                                             max_iter=2000, random_state=seed))]),
                        {"sel__k": K_GRID, "clf__C": [0.01, 0.1, 1.0]}),
        "random forest": (Pipeline([("sel", SelectKBest(f_classif)),
                                    ("clf", RandomForestClassifier(n_estimators=300, random_state=seed,
                                                                   min_samples_leaf=2, n_jobs=1))]),
                          {"sel__k": K_GRID, "clf__max_features": ["sqrt"]}),
    }


def nested_predict(X, y, groups, name, pipe, grid, a):
    oof = np.full(len(y), np.nan)
    chosen = []
    for tr, te in GroupKFold(n_splits=a.outer_folds).split(X, y, groups):
        inner = list(GroupKFold(n_splits=a.inner_folds).split(X[tr], y[tr], groups[tr]))
        gs = GridSearchCV(pipe, grid, cv=inner, scoring="roc_auc", n_jobs=1)
        gs.fit(X[tr], y[tr])
        oof[te] = gs.predict_proba(X[te])[:, 1]
        chosen.append(gs.best_params_)
    return oof, chosen


def score(oof, y, groups):
    per_sample = auc(oof[y == 1], oof[y == 0])
    df = pd.DataFrame(dict(g=groups, y=y, p=oof)).groupby("g").agg(y=("y", "first"), p=("p", "mean"))
    per_subject = auc(df.p[df.y == 1].values, df.p[df.y == 0].values)
    return per_sample, per_subject


def main(argv=None):
    a = parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    t0 = time.time()

    shared = set(pd.read_csv(os.path.join(a.data_dir, "probes_shared.txt"), header=None)[0])
    M = pd.read_csv(os.path.join(a.data_dir, "GSE142512_Mvalues.normalized.EPIC.txt.gz"),
                    sep="\t", index_col=0, low_memory=False).astype(np.float32)
    M.index = M.index.astype(str).str.strip('"')

    meta = pd.read_csv(a.meta)
    meta["sentrix"] = meta["title"].str.extract(r"\[(\d{9,12}_R\d{2}C\d{2})\]")[0]
    meta = meta.set_index("sentrix")
    cols = [c for c in M.columns if c in meta.index]
    M = M[cols]
    ph = meta.loc[cols]
    y = (ph["t1d status"].values == "T1D case").astype(int)
    groups = ph["subject id"].astype(str).values
    keep = ~np.isnan(M.values).any(1)
    M = M[keep]
    print(f"[{time.time()-t0:7.1f}s] EPIC samples {M.shape[1]}, subjects {len(set(groups))}, "
          f"cases {int(y.sum())} controls {int((1-y).sum())}, probes {M.shape[0]}", flush=True)

    panels = {"native EPIC": M.index.values,
              "harmonised shared": np.array([p for p in M.index if p in shared])}
    rows, params = [], {}
    rng = np.random.default_rng(a.seed)
    for pname, probes in panels.items():
        X = M.loc[probes].values.T.astype(np.float32)
        print(f"[{time.time()-t0:7.1f}s] panel '{pname}': {X.shape[1]} probes", flush=True)
        for mname, (pipe, grid) in models(a.seed).items():
            oof, chosen = nested_predict(X, y, groups, mname, pipe, grid, a)
            ps, pj = score(oof, y, groups)
            params[f"{pname}|{mname}"] = [{k: str(v) for k, v in c.items()} for c in chosen]
            null = []
            if a.n_perm:
                uniq = pd.unique(groups)
                lab = pd.Series(y, index=groups).groupby(level=0).first()
                for _ in range(a.n_perm):
                    perm = pd.Series(rng.permutation(lab.values), index=lab.index)
                    yp = perm.loc[groups].values
                    o, _c = nested_predict(X, yp, groups, mname, pipe, grid, a)
                    null.append(score(o, yp, groups)[1])
            p_emp = float((np.sum(np.array(null) >= pj) + 1) / (len(null) + 1)) if null else np.nan
            rows.append(dict(panel=pname, n_probes=int(X.shape[1]), model=mname,
                             auc_sample=ps, auc_subject=pj,
                             null_median=float(np.median(null)) if null else np.nan,
                             null_q95=float(np.quantile(null, .95)) if null else np.nan,
                             p_permutation=p_emp, n_perm=len(null)))
            print(f"[{time.time()-t0:7.1f}s]   {mname}: AUC subject {pj:.3f} "
                  f"(sample {ps:.3f}), permutation p = {p_emp:.3f}", flush=True)

    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(a.out_dir, "ml_panel_comparison.csv"), index=False)
    with open(os.path.join(a.out_dir, "ml_selected_params.json"), "w") as fh:
        json.dump(params, fh, indent=1)
    with open(os.path.join(a.out_dir, "provenance.json"), "w") as fh:
        json.dump(dict(script=os.path.basename(__file__), date=date.today().isoformat(),
                       accession="GSE142512", outcome="type 1 diabetes case/control",
                       n_samples=int(M.shape[1]), n_subjects=int(len(set(groups))),
                       cases=int(y.sum()), controls=int((1 - y).sum()),
                       outer_folds=a.outer_folds, inner_folds=a.inner_folds,
                       n_perm=a.n_perm, seed=a.seed, k_grid=K_GRID,
                       unit_of_replication="participant"), fh, indent=1)
    print(res.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
