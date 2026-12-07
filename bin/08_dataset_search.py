#!/usr/bin/env python3
"""
08_dataset_search.py -- structured search of GEO for datasets that could
replicate or validate the GSE237561 analysis, and the eligibility decision for
each candidate.

The pipeline is built on one dataset. That is a defensible choice only if the
search behind it is recorded, so this stage runs the search rather than
asserting its result. Six queries are issued against the GEO DataSets database
through the Entrez E-utilities; hits are reduced to human DNA methylation
series and screened against the criteria below.

  primary (biological replication)
      human peripheral tissue, Infinium array, documented clozapine exposure,
      repeated measurements within participant, participant identifiers and
      treatment timepoints, data publicly accessible

  relaxed (methodological validation)
      clozapine and psychiatric phenotype dropped; what matters instead is the
      SAME biological samples assayed on both array generations, which is the
      contrast GSE237561 structurally cannot provide

Outputs
  queries.json        the exact query strings and the hit count each returned
  screened_hits.csv   every human methylation series returned, with the
                      keyword flags used for screening
  eligibility.csv     the candidate table with the decision and its reason

Usage
  python 08_dataset_search.py --out-dir results/dataset_search [--email you@inst.ac.uk]
"""
from __future__ import annotations

import argparse, json, os, sys, time
from datetime import date

import pandas as pd
import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

QUERIES = {
    "clozapine AND methylation":
        "clozapine AND (methylation[All Fields] OR methylome[All Fields])",
    "antipsychotic AND methylation":
        "antipsychotic* AND (methylation[All Fields] OR methylome[All Fields])",
    "schizophrenia AND methylation AND longitudinal":
        "schizophrenia AND methylation[All Fields] AND (longitudinal[All Fields] OR repeated[All Fields] OR \"time point\"[All Fields])",
    "treatment-resistant AND methylation":
        "(\"treatment resistant schizophrenia\"[All Fields] OR \"treatment-resistant\"[All Fields]) AND methylation[All Fields]",
    "schizophrenia blood methylation (human)":
        "schizophrenia AND methylation[All Fields] AND blood[All Fields] AND \"Homo sapiens\"[Organism]",
    "450K and EPIC matched or concordance":
        "(HumanMethylation450[All Fields] OR 450K[All Fields]) AND (MethylationEPIC[All Fields] OR EPIC[All Fields]) AND (matched[All Fields] OR concordance[All Fields] OR comparison[All Fields])",
}

# Decisions are recorded here rather than inferred from keywords: the keyword
# flags in screened_hits.csv rank candidates, a human reads the series records,
# and the reason each dataset was kept or dropped is written down.
ELIGIBILITY = [
    ("GSE237561", "TRS, clozapine initiation (KCL + Utrecht)", "126 samples / 38 participants",
     "Yes", "Yes, 3 timepoints", "450K + EPIC", "Whole blood", "Included - primary dataset",
     "The only public dataset meeting every primary criterion: documented clozapine exposure, "
     "repeated within-person measurements, participant identifiers and treatment timepoints."),
    ("GSE154566", "E-Risk longitudinal twin study", "1,177 samples / 236 individuals",
     "No", "Yes, buccal at ages 5, 10 and 18", "450K + EPIC", "Buccal and blood",
     "Included - methodological validation",
     "233 individuals have the identical age-18 blood sample assayed on both arrays (466 samples). "
     "Depositors also release shared-panel beta matrices normalised separately and together."),
    ("GSE142512", "DAISY type 1 diabetes", "395 samples / 174 subjects",
     "No", "Yes, 1-4 timepoints", "450K + EPIC", "Whole blood", "Assessed - not selected",
     "No subject is assayed on both platforms (0 of 174), so platform and subject are confounded "
     "exactly as in GSE237561."),
    ("GSE197136", "Psychotic disorders under clozapine", "32 samples",
     "Yes", "No", "EPIC", "Peripheral blood leukocytes", "Assessed - not selected",
     "Cross-sectional: all 32 deposited samples are clozapine-treated, with no repeated measures, "
     "no participant identifiers and no deposited treatment-naive comparison group."),
    ("GSE86829 / GSE86831 / GSE86832", "Pidsley et al. EPIC evaluation", "15 + 15 + 9 profiles",
     "No", "No", "450K + EPIC (+ WGBS)", "Blood, cell lines, fibroblasts", "Assessed - not selected",
     "Matched material across platforms but only 15 profiles per array and no repeated measurements; "
     "GSE154566 provides the same contrast with 233 matched pairs."),
    ("GSE158716", "Lymphoblastoid cell line clozapine exposure", "92 samples",
     "Yes (in vitro)", "Exposure time 24 h / 96 h", "Methylation array", "Cell lines", "Excluded",
     "In vitro cell line model, not patient tissue; no clinical participants or treatment timepoints."),
    ("GSE88716", "Cell-type-specific brain methylomes", "94 samples",
     "Mentioned only", "No", "RRBS", "Brain", "Excluded",
     "Sequencing-based brain methylomes; not array data and not comparable to the harmonised panel."),
    ("GSE111165", "Live brain vs peripheral tissue within individuals", "147 samples",
     "No", "No", "450K + EPIC", "Brain, blood, saliva, buccal", "Excluded for validation",
     "Within-individual brain-periphery comparison; relevant to the blood-as-surrogate limitation "
     "rather than to cross-array region detection."),
    ("GSE75073 / GSE92577 / GSE92579 / GSE95163 / GSE231532 / GSE271697",
     "Platform and protocol validation studies", "4-93 samples each",
     "No", "No", "450K + EPIC", "Tumour, placenta, mixed", "Excluded",
     "Technical platform-validation series in unrelated tissues, with no longitudinal design."),
]
ELIGIBILITY_COLS = ["dataset", "cohort", "n", "clozapine", "longitudinal", "platform",
                    "tissue", "decision", "reason"]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--email", default=None, help="contact address passed to E-utilities")
    p.add_argument("--retmax", type=int, default=300)
    return p.parse_args(argv)


def eget(fn, params, email=None, tries=4):
    params = dict(params); params["retmode"] = "json"
    if email:
        params["email"] = email
    for i in range(tries):
        try:
            r = requests.get(EUTILS + fn, params=params, timeout=60)
            if r.status_code == 200:
                return r.json()
        except requests.RequestException:
            pass
        time.sleep(3 * (i + 1))
    return None


def main(argv=None):
    a = parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)

    counts, ids = {}, {}
    for label, term in QUERIES.items():
        res = eget("esearch.fcgi", {"db": "gds", "term": term, "retmax": a.retmax}, a.email)
        idl = res["esearchresult"]["idlist"] if res else []
        counts[label] = int(res["esearchresult"]["count"]) if res else -1
        ids[label] = idl
        print(f"{label:48s} {counts[label]:>5} hits")
        time.sleep(0.4)

    allids = sorted({i for v in ids.values() for i in v})
    recs = []
    for i in range(0, len(allids), 100):
        s = eget("esummary.fcgi", {"db": "gds", "id": ",".join(allids[i:i + 100])}, a.email)
        if not s:
            continue
        for k, v in s["result"].items():
            if k == "uids":
                continue
            recs.append(dict(uid=k, accession=v.get("accession"), n_samples=v.get("n_samples"),
                             gds_type=v.get("gdsType"), taxon=v.get("taxon"),
                             title=v.get("title", ""), summary=v.get("summary", "")))
        time.sleep(0.4)

    df = pd.DataFrame(recs).drop_duplicates("accession")
    gse = df[df["accession"].astype(str).str.startswith("GSE")].copy()
    human = gse["taxon"].astype(str).str.contains("Homo sapiens", na=False)
    meth = (gse["gds_type"].astype(str).str.contains("Methylation", case=False, na=False)
            | gse["title"].str.contains("methylat", case=False, na=False)
            | gse["summary"].str.contains("methylat", case=False, na=False))
    hits = gse[human & meth].copy()
    blob = (hits["title"] + " " + hits["summary"]).str.lower()
    hits["flag_clozapine"] = blob.str.contains("clozapine")
    hits["flag_schizophrenia"] = blob.str.contains("schizophren|psychosis|antipsychotic")
    hits["flag_longitudinal"] = blob.str.contains("longitudinal|repeated|follow-up|time ?point|baseline|before and after")
    hits["flag_both_arrays"] = blob.str.contains("450k|humanmethylation450") & blob.str.contains("epic|850k")
    hits.to_csv(os.path.join(a.out_dir, "screened_hits.csv"), index=False)

    pd.DataFrame(ELIGIBILITY, columns=ELIGIBILITY_COLS).to_csv(
        os.path.join(a.out_dir, "eligibility.csv"), index=False)
    with open(os.path.join(a.out_dir, "queries.json"), "w") as fh:
        json.dump(dict(date=date.today().isoformat(), queries=QUERIES, counts=counts,
                       unique_records=len(allids), human_methylation_series=int(len(hits))), fh, indent=1)

    print(f"\n{len(allids)} unique GEO records, {len(hits)} human methylation series screened")
    print(hits.loc[hits.flag_clozapine, ["accession", "n_samples", "title"]].to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
