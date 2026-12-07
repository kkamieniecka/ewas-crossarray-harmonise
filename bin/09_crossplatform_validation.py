#!/usr/bin/env python3
"""
09_crossplatform_validation.py -- external validation of cross-array agreement
on samples that ARE measured on both array generations.

GSE237561 cannot answer the question this pipeline is built around. No subject
appears on both arrays there, so array type is collinear with cohort and with
chip, and cross-array agreement can only be assessed indirectly, by correlating
effect estimates fitted separately in the two cohorts (stage 06,
`cross_array_r`). That indirect measure has never been calibrated against a
direct one.

GSE154566 (E-Risk longitudinal twin study) supplies the missing contrast: 233
individuals whose identical age-18 blood sample was assayed on BOTH the 450K and
the EPIC array, released by the depositors on the shared 450K/EPIC probe panel
and normalised within platform. Three questions are answered on that panel.

  1. identity      does a sample still match itself across a platform change,
                   and what defeats the match? Reported with monozygotic
                   co-twins separated from unrelated individuals, because
                   co-twins share the genotype that drives array identity
                   signal (cf. stage 07).

  2. agreement     per-probe correlation between platforms across the 233
                   individuals, the signed platform offset (EPIC - 450K) and
                   the absolute difference, stratified by how variable the
                   probe is between individuals. A probe that does not vary
                   cannot correlate, so correlation alone would misreport
                   agreement as failure.

  3. calibration   the GSE237561 design is reproduced deliberately: two
                   disjoint, genetically independent groups of individuals, one
                   assigned to the 450K matrix and the other to EPIC, a
                   per-probe effect fitted separately within each, and the two
                   effect vectors correlated -- exactly the stage 06 statistic.
                   The same split is then re-run with both groups on the SAME
                   platform. The difference between the two is the part of the
                   attenuation that platform is responsible for; the remainder
                   is sampling noise.

Inputs are the depositors' supplementary files, which are not committed:

  GSE154566_Overlaping_probes_normalised_seperately_450K_betas.csv.gz
  GSE154566_Overlaping_probes_normalised_seperately_EPIC_betas.csv.gz
  GSE154566_Overlaping_probes_normalised_seperately_450K_pheno.csv.gz
  GSE154566_Overlaping_probes_normalised_seperately_EPIC_pheno.csv.gz

from https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154566/suppl/

Usage
  python 09_crossplatform_validation.py --data-dir data/GSE154566 \
      --out-dir results/GSE154566 [--seed 7]
"""
from __future__ import annotations

import argparse, json, os, sys
from datetime import date

import numpy as np
import pandas as pd

PANEL_SIZES = (1_000, 5_000, 20_000, 50_000, 100_000)
SD_EDGES = (0.0, 0.01, 0.02, 0.05, 1.0)
N_SPLITS_HALF = 30
N_SPLITS_SIZED = 100
SIZED_N1, SIZED_N2 = 26, 12          # matches GSE237561: 26 subjects on 450K, 12 on EPIC
MIN_PER_SEX = 3


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-dir", required=True, help="directory holding the four GEO supplementary files")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--seed", type=int, default=7)
    p.add_argument("--figure", action="store_true", help="also render the three-panel figure")
    return p.parse_args(argv)


# ---------------------------------------------------------------- loading
def load(data_dir):
    stem = os.path.join(data_dir, "GSE154566_Overlaping_probes_normalised_seperately_")
    ph450 = pd.read_csv(stem + "450K_pheno.csv.gz")
    phEPIC = pd.read_csv(stem + "EPIC_pheno.csv.gz")
    b450 = pd.read_csv(stem + "450K_betas.csv.gz", index_col=0, low_memory=False)
    bEPIC = pd.read_csv(stem + "EPIC_betas.csv.gz", index_col=0, low_memory=False)
    if not b450.index.equals(bEPIC.index):
        raise SystemExit("probe sets differ between the two platform files")

    m450 = ph450.set_index("Basename")["TwinID"].reindex(b450.columns)
    mEP = phEPIC.set_index("Basename")["TwinID.y"].reindex(bEPIC.columns)
    common = sorted(set(m450.dropna()) & set(mEP.dropna()))

    A = b450.loc[:, m450.isin(common)].copy(); A.columns = m450[m450.isin(common)].values
    B = bEPIC.loc[:, mEP.isin(common)].copy(); B.columns = mEP[mEP.isin(common)].values
    A = A[common].astype(np.float32); B = B[common].astype(np.float32)

    keep = ~(np.isnan(A.values).any(1) | np.isnan(B.values).any(1))
    A, B = A[keep], B[keep]

    meta = ph450.set_index("TwinID").reindex(common)
    return A, B, meta, common


# ---------------------------------------------------------------- helpers
def zcols(M):
    Z = M - M.mean(0, keepdims=True)
    Z /= (Z.std(0, keepdims=True) + 1e-12)
    return Z.astype(np.float32)


def auc(pos, neg):
    allv = np.concatenate([pos, neg])
    r = pd.Series(allv).rank().values
    return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def to_m(M):
    c = np.clip(M, 1e-3, 1 - 1e-3)
    return np.log2(c / (1 - c)).astype(np.float32)


def group_effect(Mat, rows, y):
    sub = Mat[:, rows]; yy = y[rows]
    return sub[:, yy == 1].mean(1) - sub[:, yy == 0].mean(1)


def sign_concordance(e1, e2):
    m = (e1 != 0) & (e2 != 0)
    return float(np.mean(np.sign(e1[m]) == np.sign(e2[m])))


# ---------------------------------------------------------------- analyses
def identity_tracking(Av, Bv, fam, order):
    self_mask = np.eye(len(fam), dtype=bool)
    cotwin = (fam[:, None] == fam[None, :]) & ~self_mask
    rows = []
    for k in list(PANEL_SIZES) + [Av.shape[0]]:
        idx = order[:k]
        C = (zcols(Av[idx]).T @ zcols(Bv[idx])) / k
        top_all = top_excl = 0
        for i in range(C.shape[0]):
            row = C[i]
            top_all += row[i] >= row.max()
            r2 = row.copy(); r2[cotwin[i]] = -np.inf
            top_excl += r2[i] >= r2.max()
        d = np.diag(C); ct = C[cotwin]; un = C[~(self_mask | cotwin)]
        rows.append(dict(n_probes=k, top1_all=int(top_all), top1_excl_cotwin=int(top_excl),
                         n_individuals=C.shape[0],
                         median_self=float(np.median(d)), median_cotwin=float(np.median(ct)),
                         median_unrelated=float(np.median(un)),
                         auc_self_vs_unrelated=auc(d, un), auc_self_vs_cotwin=auc(d, ct)))
    return pd.DataFrame(rows), cotwin, self_mask


def probe_agreement(Av, Bv, probes):
    diff = Bv - Av
    za = Av - Av.mean(1, keepdims=True)
    zb = Bv - Bv.mean(1, keepdims=True)
    r = (za * zb).sum(1) / (np.sqrt((za ** 2).sum(1) * (zb ** 2).sum(1)) + 1e-12)
    pp = pd.DataFrame(dict(probe=probes, r=r, bias=diff.mean(1), mad=np.abs(diff).mean(1),
                           sd450=Av.std(1), sdEPIC=Bv.std(1),
                           mean_beta=(Av.mean(1) + Bv.mean(1)) / 2))
    strata = []
    for lo, hi in zip(SD_EDGES[:-1], SD_EDGES[1:]):
        m = (pp.sd450 >= lo) & (pp.sd450 < hi)
        strata.append(dict(sd_lower=lo, sd_upper=hi, n_probes=int(m.sum()),
                           median_r=float(pp.r[m].median()), median_abs_diff=float(pp.mad[m].median()),
                           median_bias=float(pp.bias[m].median())))
    return pp, pd.DataFrame(strata)


def calibration(Ma, Mb, y, fam, strata_masks, sizes, n_splits, seed0, label):
    ufam = pd.unique(fam)
    out = []
    for s in range(n_splits):
        rng = np.random.default_rng(seed0 + s)
        if sizes is None:                       # half-cohort split, whole families kept together
            f = ufam.copy(); rng.shuffle(f)
            g1 = set(f[:len(f) // 2])
            h = np.array([x in g1 for x in fam])
            i1, i2 = np.where(h)[0], np.where(~h)[0]
        else:                                    # one individual per family, sized to GSE237561
            n1, n2 = sizes
            i1 = i2 = None
            for _ in range(200):
                f = ufam.copy(); rng.shuffle(f)
                pick = np.array([np.where(fam == fid)[0][0] for fid in f]); rng.shuffle(pick)
                a, b = pick[:n1], pick[n1:n1 + n2]
                if min(y[a].sum(), n1 - y[a].sum(), y[b].sum(), n2 - y[b].sum()) >= MIN_PER_SEX:
                    i1, i2 = a, b; break
            if i1 is None:
                continue
        e450_1, e450_2 = group_effect(Ma, i1, y), group_effect(Ma, i2, y)
        eEP_1, eEP_2 = group_effect(Mb, i1, y), group_effect(Mb, i2, y)
        pairs = {"cross-platform (450K vs EPIC)": (e450_1, eEP_2),
                 "same platform (450K vs 450K)": (e450_1, e450_2),
                 "same platform (EPIC vs EPIC)": (eEP_1, eEP_2)}
        for cond, (x, z) in pairs.items():
            for sname, mask in strata_masks.items():
                out.append(dict(split=s, design=label, condition=cond, stratum=sname,
                                r=float(np.corrcoef(x[mask], z[mask])[0, 1]),
                                sign_concordance=sign_concordance(x[mask], z[mask])))
    return pd.DataFrame(out)


def main(argv=None):
    a = parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    A, B, meta, common = load(a.data_dir)
    Av, Bv = A.values, B.values
    fam = meta["FamilyID"].values
    sexF = (meta["SEX"].values == "F").astype(float)
    order = np.argsort(-np.minimum(Av.std(1), Bv.std(1)))

    ident, cotwin, self_mask = identity_tracking(Av, Bv, fam, order)
    ident.to_csv(os.path.join(a.out_dir, "identity_tracking.csv"), index=False)

    pp, strata_tab = probe_agreement(Av, Bv, A.index)
    pp.to_csv(os.path.join(a.out_dir, "probe_agreement.csv.gz"), index=False, compression="gzip")
    strata_tab.to_csv(os.path.join(a.out_dir, "probe_agreement_by_variability.csv"), index=False)

    Ma, Mb = to_m(Av), to_m(Bv)
    truth = np.abs(group_effect(Ma, np.arange(len(sexF)), sexF))
    q90, q99 = np.quantile(truth, 0.90), np.quantile(truth, 0.99)
    strata_masks = {"all probes": np.ones_like(truth, dtype=bool),
                    "top 1% effects": truth >= q99,
                    "middle (90-99%)": (truth >= q90) & (truth < q99),
                    "lower 90% (small effects)": truth < q90}

    cal_half = calibration(Ma, Mb, sexF, fam, strata_masks, None, N_SPLITS_HALF, a.seed, "half cohort")
    cal_size = calibration(Ma, Mb, sexF, fam, strata_masks, (SIZED_N1, SIZED_N2),
                           N_SPLITS_SIZED, a.seed + 1000, f"sized {SIZED_N1} vs {SIZED_N2}")
    cal = pd.concat([cal_half, cal_size], ignore_index=True)
    cal.to_csv(os.path.join(a.out_dir, "effect_correlation_splits.csv.gz"), index=False, compression="gzip")
    summ = (cal.groupby(["design", "stratum", "condition"])
               .agg(r_mean=("r", "mean"), r_sd=("r", "std"), sign_mean=("sign_concordance", "mean"),
                    n_splits=("r", "size")).reset_index())
    summ.to_csv(os.path.join(a.out_dir, "effect_correlation_summary.csv"), index=False)

    prov = dict(script=os.path.basename(__file__), date=date.today().isoformat(), seed=a.seed,
                accession="GSE154566", n_individuals=len(common), n_probes=int(A.shape[0]),
                n_families=int(pd.Series(fam).nunique()), n_mz_pairs=int(cotwin.sum() / 2),
                exposure="sex", panel_sizes=list(PANEL_SIZES),
                n_splits=dict(half_cohort=N_SPLITS_HALF, sized=N_SPLITS_SIZED),
                median_platform_bias_epic_minus_450k=float(np.median(pp.bias)),
                median_abs_difference=float(np.median(pp.mad)),
                pct_probes_abs_diff_gt_0_05=float(100 * (pp.mad > 0.05).mean()),
                median_probe_r=float(np.median(pp.r)))
    with open(os.path.join(a.out_dir, "provenance.json"), "w") as fh:
        json.dump(prov, fh, indent=1)

    if a.figure:
        render_figure(Av, Bv, order, cotwin, self_mask, strata_tab, summ, a.out_dir)

    print(json.dumps(prov, indent=1))
    print(ident.to_string(index=False))
    print(summ[summ.design.str.startswith("sized")].to_string(index=False))
    return 0


def render_figure(Av, Bv, order, cotwin, self_mask, strata_tab, summ, out_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    NAVY, RED, BLUE, GREY = "#1B3A52", "#8B1A1A", "#2E5F8A", "#8A8A8A"
    k = 50_000; idx = order[:k]
    C = (zcols(Av[idx]).T @ zcols(Bv[idx])) / k
    d, ct, un = np.diag(C), C[cotwin], C[~(self_mask | cotwin)]

    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.5))
    bins = np.linspace(0.80, 1.0, 70)
    ax = axes[0]
    ax.hist(un, bins=bins, color=GREY, alpha=.8, label="unrelated pairs")
    ax.hist(ct, bins=bins, color=BLUE, alpha=.85, label="MZ co-twin")
    ax.hist(d, bins=bins, color=RED, alpha=.85, label="same person")
    ax.set_yscale("log"); ax.set_xlabel("cross-platform correlation"); ax.set_ylabel("pairs")
    ax.set_title("Identity survives the platform change", loc="left", fontsize=8)
    ax.legend(frameon=False, fontsize=6, loc="upper left")

    ax = axes[1]
    labs = [f"<{SD_EDGES[1]:g}"] + [f"{lo:g}-{hi:g}" for lo, hi in zip(SD_EDGES[1:-2], SD_EDGES[2:-1])] + [f">{SD_EDGES[-2]:g}"]
    ax.bar(np.arange(len(strata_tab)), strata_tab.median_r, color=NAVY, width=.62)
    for xi, v in zip(np.arange(len(strata_tab)), strata_tab.median_r):
        ax.text(xi, v + 0.03, f"{v:.2f}", ha="center", fontsize=6)
    ax.set_xticks(np.arange(len(strata_tab))); ax.set_xticklabels(labs, fontsize=6)
    ax.set_ylim(0, 1); ax.set_xlabel("between-individual SD of beta")
    ax.set_ylabel("median cross-platform r")
    ax.set_title("Agreement tracks probe variability", loc="left", fontsize=8)

    ax = axes[2]
    s = summ[summ.design.str.startswith("sized")]
    order_s = ["top 1% effects", "middle (90-99%)", "lower 90% (small effects)"]
    cross = [s[(s.stratum == t) & (s.condition.str.startswith("cross"))].r_mean.iloc[0] for t in order_s]
    same = [s[(s.stratum == t) & (s.condition == "same platform (450K vs 450K)")].r_mean.iloc[0] for t in order_s]
    x = np.arange(3); w = .36
    ax.bar(x - w / 2, same, width=w, color=GREY, label="same platform")
    ax.bar(x + w / 2, cross, width=w, color=RED, label="different platforms")
    ax.set_xticks(x); ax.set_xticklabels(["top 1%", "90-99%", "lower 90%"], fontsize=6)
    ax.set_ylim(0, 1.05); ax.set_xlabel("effect-size stratum")
    ax.set_ylabel("r between half-cohort\neffect estimates")
    ax.set_title("Attenuation is sampling noise", loc="left", fontsize=8)
    ax.legend(frameon=False, fontsize=6, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig_crossplatform_validation.png"), dpi=400, facecolor="white")


if __name__ == "__main__":
    sys.exit(main())
