"""Matched five-repetition permutation p-values for the four main arms.

Null statistic for permutation i = the same summary as the observed one, computed
from that permutation's five repetitions (rep 1 from the original checkpoint,
reps 2-5 from matched_null.py). Two summaries: the mean of the five repetition
scores ("mean"), and the score of the repetition-averaged predictions
("averaged"). p = (1 + #null >= observed) / (1 + 100).
"""
import importlib, json, os, sys
import numpy as np, pandas as pd

from pathlib import Path
REPO = str(Path(__file__).resolve().parents[1])
sys.path.insert(0, REPO + "/bin")
CACHE = sys.argv.pop(1)  # usage: 17_summarise_matched_null.py CACHE_DIR [ARM ...]
D = REPO + "/results/ml_matched_null/checkpoints"
m14 = importlib.import_module("14_ml_clozapine")
m12 = importlib.import_module("12_ml_strengthened")

ARMS = {
    "clz_exposure": ("GSE237561", "Exposure, L2, cell-adjusted", "exposure__cells__cpg__l2"),
    "clz_days": ("GSE237561", "Duration, ridge, cell-adjusted", "days__cells__cpg__ridge"),
    "t1d_native": ("GSE142512", "Native EPIC, L2, CpGs", "native__cpg__l2"),
    "t1d_harmonised": ("GSE142512", "Harmonised, L2, CpGs", "harmonised__cpg__l2"),
}

meta = pd.read_csv(CACHE + "/gse237561/meta.csv", index_col=0, dtype={"participant_id": str})
pr = pd.read_csv(CACHE + "/gse237561/probes.csv")  # load() order only affects probes, not samples
g7 = meta.participant_id.values
days = meta["days.on.clozapine"].astype(float).values
m2 = pd.read_csv(CACHE + "/gse142512/epic_meta.csv", index_col=0)
y12 = (m2["t1d status"].values == "T1D case").astype(int)
g12 = m2["subject id"].astype(str).values
lab12 = pd.Series(y12, index=g12).groupby(level=0).first()
Y12 = np.array([pd.Series(np.random.default_rng([1, 7, i]).permutation(lab12.values),
                          index=lab12.index).loc[g12].values for i in range(100)])

def score12(o, yp):
    d = m12.per_participant(o, yp, g12)
    return m12.auc(d.p.values, d.y.values)

rows, nulls = [], {}
WANT = sys.argv[1:] or list(ARMS)
for arm, (cohort, label, tag) in ARMS.items():
    if arm not in WANT:
        continue
    if arm.startswith("clz"):
        target = "exposure" if arm == "clz_exposure" else "days"
        lab = (days > 0).astype(int) if target == "exposure" else days
        LAB = np.vstack([m14.permute_within(lab, g7, np.random.default_rng([1, 7, i])) for i in range(100)])
        sc = lambda o, l: m14.score(o, l, g7, target)
        ck1 = f"{REPO}/results/GSE237561/ml_clozapine/checkpoints/{tag}__null100.npz"
        js = json.load(open(f"{REPO}/results/GSE237561/ml_clozapine/arm__{tag}.json"))
        obs_reps, obs_avg = js["score_repeats"], js["score_repeat_averaged"]
    else:
        LAB = Y12
        sc = score12
        ck1 = f"{REPO}/results/GSE142512/ml_strengthened/checkpoints/{tag}__null100.npz"
        js = json.load(open(f"{REPO}/results/GSE142512/ml_strengthened/arm__{tag}.json"))
        obs_reps, obs_avg = js["auc_repeats"], js["auc_repeat_averaged"]
    oofs = [np.load(ck1)["oof"]]
    for r in range(2, 6):
        z = np.load(f"{D}/{arm}__null100__rep{r}.npz")
        assert int(z["done"]) == 5, (arm, r, int(z["done"]))
        oofs.append(z["oof"])
    O = np.stack(oofs)                                    # reps x perms x samples
    assert not np.isnan(O).any()
    per_rep = np.array([[sc(O[r, i], LAB[i]) for i in range(100)] for r in range(5)])
    null_mean = per_rep.mean(0)
    null_avg = np.array([sc(O[:, i].mean(0), LAB[i]) for i in range(100)])
    obs_mean = float(np.mean(obs_reps))
    p = lambda nl, ob: float((np.sum(nl >= ob - 1e-12) + 1) / (len(nl) + 1))
    rows.append(dict(cohort=cohort, arm=label, n_perm=100,
                     obs_rep1=obs_reps[0], null_rep1_q95=float(np.quantile(per_rep[0], .95)), p_rep1=p(per_rep[0], obs_reps[0]),
                     obs_mean=obs_mean, null_mean_median=float(np.median(null_mean)), null_mean_q95=float(np.quantile(null_mean, .95)),
                     p_matched_mean=p(null_mean, obs_mean),
                     obs_averaged=obs_avg, null_averaged_q95=float(np.quantile(null_avg, .95)),
                     p_matched_averaged=p(null_avg, obs_avg),
                     p_old_mean_vs_rep1_null=p(per_rep[0], obs_mean)))
    nulls[arm] = dict(per_rep=per_rep.tolist(), null_averaged=null_avg.tolist())

res = pd.DataFrame(rows)
OUTD = REPO + "/results/ml_matched_null"
if set(WANT) == set(ARMS):
    res.to_csv(OUTD + "/matched_permutation_results.csv", index=False)
    json.dump(nulls, open(OUTD + "/matched_null_distributions.json", "w"))
pd.set_option("display.width", 250)
print(res.round(4).to_string(index=False))
