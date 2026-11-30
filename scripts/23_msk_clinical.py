"""Clinical correlates of truncating clones in the newly selected genes (MSK-CH 2023 blood calls linked to MSK-CHORD 2024).

Cohort: MSK-CH patients with an MSK-CHORD record (overall survival is measured from first tumour sequencing, when the
blood comparator is drawn; checked: living patients' survival time equals their last timeline day after sequencing).
Exposures (blood-specific calls: blood VAF >= 2% and >= 3x tumour VAF):
  new_ch   : truncating (nonsense, frameshift, splice site) in MGA, ARID2, ARID1A or KMT2C
  canon_ch : putative-driver CH (cBioPortal CH-PD) in any other gene
Models: (1) logistic carrier status ~ age/10 + sex + prior cytotoxic chemotherapy + prior radiation, with PPM1D as a
therapy-associated positive control; (2) Cox overall survival stratified by cancer type, adjusted for age/10, sex,
stage (IV vs I-III) and canonical CH; clone size split at blood VAF 10%.
"""
import sys
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.duration.hazard_regression import PHReg
from rdata.proj import Project

P = Project(__file__)
CH = P.root / "raw/msk_ch_2023/data_mutations.txt"
CD = "data/msk_chord_2024/"
NEW = ["MGA", "ARID2", "ARID1A", "KMT2C"]
TRUNC = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site"}
CYTO_SUB = {"Chemo"}

with P.run(__file__, params={"new_genes": NEW, "blood_vaf_min": 0.02, "blood_to_tumour": 3, "large_clone_vaf": 0.10}) as run:
    run.input("msk_ch_2023:data_mutations.txt", path=str(CH))
    for f in ["data_clinical_patient.txt", "data_timeline_treatment.txt", "data_timeline_radiation.txt", "data_clinical_sample.txt"]:
        run.input(f"msk_chord_2024:{f}", path=CD + f, url="https://www.cbioportal.org/study/summary?id=msk_chord_2024")
    m = pd.read_csv(CH, sep="\t", low_memory=False)
    m["vb"] = m.n_alt_count / (m.n_alt_count + m.n_ref_count)
    m["vt"] = (m.t_alt_count / (m.t_alt_count + m.t_ref_count)).fillna(0)
    m = m[(m.vb >= 0.02) & (m.vb >= 3 * m.vt)].copy()
    m["patient"] = m.Tumor_Sample_Barcode.str.replace(r"-N\d+-.*$", "", regex=True)
    m["trunc"] = m.Variant_Classification.isin(TRUNC)
    new = m[m.Hugo_Symbol.isin(NEW) & m.trunc].groupby("patient").vb.max().rename("new_vaf")
    canon = m[(m.cbp_driver_annotation == "CH-PD") & ~m.Hugo_Symbol.isin(NEW)].groupby("patient").vb.max().rename("canon_vaf")
    ppm1d = m[(m.Hugo_Symbol == "PPM1D") & m.trunc].groupby("patient").vb.max().rename("ppm1d_vaf")
    pt = pd.read_csv(CD + "data_clinical_patient.txt", sep="\t", comment="#")
    smp = pd.read_csv(CD + "data_clinical_sample.txt", sep="\t", comment="#", usecols=["PATIENT_ID", "CANCER_TYPE"])
    ctype = smp.groupby("PATIENT_ID").CANCER_TYPE.agg(lambda x: x.mode().iloc[0])
    chp = set(pd.read_csv(P.root / "raw/msk_ch_2023/data_clinical_sample.txt", sep="\t", comment="#").PATIENT_ID)
    tr = pd.read_csv(CD + "data_timeline_treatment.txt", sep="\t", comment="#", low_memory=False)
    rad = pd.read_csv(CD + "data_timeline_radiation.txt", sep="\t", comment="#", low_memory=False)
    prior_chemo = set(tr[(tr.SUBTYPE.isin(CYTO_SUB)) & (pd.to_numeric(tr.START_DATE, errors="coerce") < 0)].PATIENT_ID)
    prior_rad = set(rad[pd.to_numeric(rad.START_DATE, errors="coerce") < 0].PATIENT_ID)
    d = pt[pt.PATIENT_ID.isin(chp)].set_index("PATIENT_ID").join([new, canon, ppm1d]).join(ctype.rename("ctype"))
    d["age"] = pd.to_numeric(d.CURRENT_AGE_DEID, errors="coerce") - d.OS_MONTHS / 12
    d["age10"] = d.age / 10
    d["male"] = (d.GENDER == "Male").astype(int)
    d["chemo"] = d.index.isin(prior_chemo).astype(int)
    d["radio"] = d.index.isin(prior_rad).astype(int)
    d["stage4"] = (d.STAGE_HIGHEST_RECORDED == "Stage 4").astype(int)
    d["new_any"] = d.new_vaf.notna().astype(int)
    d["new_large"] = (d.new_vaf >= 0.10).astype(int)
    d["new_small"] = (d.new_vaf.notna() & (d.new_vaf < 0.10)).astype(int)
    d["canon_any"] = d.canon_vaf.notna().astype(int)
    d["ppm1d_any"] = d.ppm1d_vaf.notna().astype(int)
    d["event"] = d.OS_STATUS.astype(str).str.startswith("1").astype(int)
    d = d[d.age.notna() & d.OS_MONTHS.notna() & (d.OS_MONTHS > 0)]
    print("cohort", len(d), "deaths", int(d.event.sum()), "new-gene carriers", int(d.new_any.sum()), "large", int(d.new_large.sum()))
    rows = []
    for y in ["new_any", "ppm1d_any", "canon_any"]:
        f = smf.logit(f"{y} ~ age10 + male + chemo + radio", data=d).fit(disp=0)
        for term in ["age10", "chemo", "radio"]:
            ci = f.conf_int().loc[term]
            rows.append({"outcome": y, "term": term, "or": float(np.exp(f.params[term])), "lo": float(np.exp(ci[0])),
                         "hi": float(np.exp(ci[1])), "p": float(f.pvalues[term]), "n_cases": int(d[y].sum())})
    assoc = pd.DataFrame(rows)
    run.table("msk_new_ch_age_therapy", assoc, note="MSK-CH x MSK-CHORD: logistic carrier status ~ age per decade + sex + prior chemo + prior radiation; PPM1D positive control")
    print(assoc.round(4).to_string(index=False))
    # Cox
    dd = d[d.ctype.notna()].copy()
    out = []
    for expo in [["new_any"], ["new_large", "new_small"]]:
        X = dd[expo + ["age10", "male", "stage4", "canon_any"]].astype(float)
        mod = PHReg(dd.OS_MONTHS.values, X.values, status=dd.event.values, strata=dd.ctype.values, ties="efron")
        r = mod.fit()
        ci = r.conf_int()
        for i, c in enumerate(X.columns):
            out.append({"model": "+".join(expo), "term": c, "hr": float(np.exp(r.params[i])), "lo": float(np.exp(ci[i, 0])),
                        "hi": float(np.exp(ci[i, 1])), "p": float(r.pvalues[i]), "n": int(X[c].sum()) if c not in ("age10",) else len(X)})
    cox = pd.DataFrame(out)
    run.table("msk_new_ch_cox", cox, note="MSK-CHORD overall survival from sequencing, Cox stratified by cancer type; new-gene truncating CH (any / VAF>=10% / <10%) adjusted for age, sex, stage IV, canonical CH")
    print(cox.round(4).to_string(index=False))
    run.table("msk_new_ch_cohort_summary", pd.DataFrame([{"cohort": len(d), "deaths": int(d.event.sum()),
              "new_any": int(d.new_any.sum()), "new_large": int(d.new_large.sum()), "canon_any": int(d.canon_any.sum()),
              "new_without_canon": int(((d.new_any == 1) & (d.canon_any == 0)).sum())}]), note="MSK-CH x MSK-CHORD cohort counts")
