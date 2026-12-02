"""CHARTER §6 items 2 (MSK part), 3, 4b and 5 (specified 2026-11-29 before these outputs existed).

MSK-CH 2023 blood calls (cBioPortal msk_ch_2023; n_* = blood, t_* = matched tumour), blood-specific filter as before
(blood VAF >= 2% and >= 3x tumour VAF), one patient counted once per gene.
  2  mode of selection: dndscv wnon vs wmis (table msk_ch_dndscv_bloodspecific); truncation positions along the protein
     (largest single-codon share; KS test against uniform over the UniProt canonical length)
  3  clone architecture: sole-driver share (no canonical CH-PD call outside the new genes) and, when co-mutated,
     share with new-gene VAF >= largest canonical VAF; TET2 and DNMT3A truncations as references
  4b carrier OR per decade of age (MSK-CHORD-linked patients) for new genes vs DNMT3A and TET2, adjusted for sex,
     prior chemotherapy and radiation
  5  blood clones also present in the matched tumour sample at VAF >= 2% / >= 5%
"""
import re
import sys
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import kstest
from rdata.proj import Project

P = Project(__file__)
CH = P.root / "raw/msk_ch_2023/data_mutations.txt"
CD = "data/msk_chord_2024/"
NEW = ["MGA", "ARID2", "ARID1A", "KMT2C"]
REF = ["DNMT3A", "TET2", "ASXL1", "PPM1D"]
TRUNC = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site"}
# UniProt canonical lengths (aa): MGA Q8IWI9, ARID2 Q68CP9, ARID1A O14497, KMT2C Q8NEZ4, DNMT3A Q9Y6K1, TET2 Q6N021
LEN = {"MGA": 3065, "ARID2": 1835, "ARID1A": 2285, "KMT2C": 4911, "DNMT3A": 912, "TET2": 2002}


def rt(name):
    with P.connect() as con:
        return con.execute(f'select * from "{name}"').df()


def codon(h):
    m = re.match(r"p\.[A-Z\*]?[a-z]{0,2}(\d+)", str(h))
    return int(m.group(1)) if m else np.nan


with P.run(__file__, params={"new_genes": NEW, "blood_vaf_min": 0.02, "blood_to_tumour": 3,
                             "tumour_vaf_thresholds": [0.02, 0.05]}) as run:
    run.input("msk_ch_2023:data_mutations.txt", path=str(CH))
    m = pd.read_csv(CH, sep="\t", low_memory=False)
    m["vb"] = m.n_alt_count / (m.n_alt_count + m.n_ref_count)
    m["vt"] = (m.t_alt_count / (m.t_alt_count + m.t_ref_count)).fillna(0)
    m["patient"] = m.Tumor_Sample_Barcode.str.replace(r"-N\d+-.*$", "", regex=True)
    m["trunc"] = m.Variant_Classification.isin(TRUNC)
    bs = m[(m.vb >= 0.02) & (m.vb >= 3 * m.vt)].copy()

    # 2. mode of selection
    dn = rt("msk_ch_dndscv_bloodspecific")
    run.input("table:msk_ch_dndscv_bloodspecific")
    mode = dn[dn.gene_name.isin(NEW + ["DNMT3A", "TET2", "ASXL1", "NIPBL", "NXF1"])][
        ["gene_name", "n_syn", "n_mis", "n_non", "n_spl", "n_ind", "wmis_cv", "wnon_cv", "wspl_cv", "wind_cv",
         "pmis_cv", "ptrunc_cv", "qmis_bh", "qtrunc_bh"]].copy()
    pos_rows = []
    for g in NEW + ["DNMT3A", "TET2"]:
        x = bs[(bs.Hugo_Symbol == g) & bs.Variant_Classification.isin(TRUNC - {"Splice_Site"})].copy()
        x["codon"] = x.HGVSp_Short.map(codon)
        x = x.dropna(subset=["codon"]).drop_duplicates(["patient", "codon"])
        if len(x) == 0:
            continue
        top = x.codon.value_counts()
        ks = kstest(x.codon / LEN[g], "uniform").pvalue
        pos_rows.append({"gene": g, "n_truncating_calls": len(x), "distinct_codons": int(top.size),
                         "top_codon": int(top.index[0]), "top_codon_share": float(top.iloc[0] / len(x)),
                         "median_rel_position": float((x.codon / LEN[g]).median()), "ks_uniform_p": float(ks)})
    pos = pd.DataFrame(pos_rows)
    mode = mode.merge(pos, left_on="gene_name", right_on="gene", how="left").drop(columns="gene")
    run.table("msk_selection_mode", mode, note="MSK-CH blood-specific: dndscv truncating vs missense dN/dS and truncation position spread (UniProt length)")
    print(mode.round(4).to_string(index=False))

    # 3. clone architecture
    canon_all = bs[bs.cbp_driver_annotation == "CH-PD"]
    arch = []
    for label, genes in [("new4", NEW), ("TET2", ["TET2"]), ("DNMT3A", ["DNMT3A"])] + [(g, [g]) for g in NEW]:
        a = bs[bs.Hugo_Symbol.isin(genes) & bs.trunc].groupby("patient").vb.max()
        c = canon_all[~canon_all.Hugo_Symbol.isin(set(NEW) | set(genes))].groupby("patient").vb.max()
        j = pd.DataFrame({"a": a}).join(c.rename("c"))
        co = j.c.notna()
        arch.append({"set": label, "carriers": len(j), "sole_driver": int((~co).sum()),
                     "sole_driver_share": float((~co).mean()), "co_mutated": int(co.sum()),
                     "a_vaf_ge_canon_share": float((j.a[co] >= j.c[co]).mean()) if co.any() else np.nan,
                     "median_vaf": float(j.a.median())})
    arch = pd.DataFrame(arch)
    run.table("msk_clone_architecture", arch, note="MSK-CH blood-specific truncations: sole-driver share and VAF rank vs largest co-occurring canonical CH-PD call")
    print(arch.round(3).to_string(index=False))

    # 5. tumour contamination
    # The public MAF lists many deletions twice, at start positions one base apart with the same protein change and the
    # same read counts (4,758 of 30,075 rows, all DEL); count each event once (2026-12-01 fix: 148 rows -> 116 events).
    EV = ["patient", "Hugo_Symbol", "HGVSp_Short", "n_alt_count", "n_ref_count"]
    cont = []
    for label, genes in [("new4", NEW)] + [(g, [g]) for g in NEW] + [("DNMT3A", ["DNMT3A"]), ("TET2", ["TET2"])]:
        x = bs[bs.Hugo_Symbol.isin(genes) & bs.trunc].drop_duplicates(EV)
        cont.append({"set": label, "calls": len(x), "tumour_vaf_ge2": int((x.vt >= 0.02).sum()),
                     "share_ge2": float((x.vt >= 0.02).mean()), "tumour_vaf_ge5": int((x.vt >= 0.05).sum()),
                     "share_ge5": float((x.vt >= 0.05).mean()), "median_blood_vaf": float(x.vb.median())})
    cont = pd.DataFrame(cont)
    run.table("msk_blood_clone_in_tumour", cont, note="MSK-CH: blood-specific truncating events (duplicate deletion records removed) also detected in the matched tumour sample")

    # 6. second truncations: carriers with two or more distinct blood-specific truncating events in the same gene
    sec = []
    for g in NEW + ["DNMT3A", "TET2", "ASXL1"]:
        x = bs[(bs.Hugo_Symbol == g) & bs.trunc].drop_duplicates(EV)
        n = x.groupby("patient").size()
        sec.append({"gene": g, "carriers": int(n.size), "two_or_more": int((n >= 2).sum()), "share": float((n >= 2).mean())})
    xs = bs[bs.Hugo_Symbol.isin(NEW) & bs.trunc].drop_duplicates(EV)
    n4 = xs.groupby(["patient", "Hugo_Symbol"]).size()
    sec.append({"gene": "new4", "carriers": int(n4.size), "two_or_more": int((n4 >= 2).sum()), "share": float((n4 >= 2).mean())})
    sec = pd.DataFrame(sec)
    run.table("msk_second_truncation", sec, note="MSK-CH: carrier-gene pairs with >= 2 distinct blood-specific truncating events in the same gene")
    print(sec.round(3).to_string(index=False))
    print(cont.round(3).to_string(index=False))

    # 4b. age per decade, new genes vs DNMT3A / TET2 (MSK-CHORD-linked patients)
    for f in ["data_clinical_patient.txt", "data_timeline_treatment.txt", "data_timeline_radiation.txt"]:
        run.input(f"msk_chord_2024:{f}", path=CD + f, url="https://www.cbioportal.org/study/summary?id=msk_chord_2024")
    pt = pd.read_csv(CD + "data_clinical_patient.txt", sep="\t", comment="#")
    chp = set(pd.read_csv(P.root / "raw/msk_ch_2023/data_clinical_sample.txt", sep="\t", comment="#").PATIENT_ID)
    tr = pd.read_csv(CD + "data_timeline_treatment.txt", sep="\t", comment="#", low_memory=False)
    rad = pd.read_csv(CD + "data_timeline_radiation.txt", sep="\t", comment="#", low_memory=False)
    prior_chemo = set(tr[(tr.SUBTYPE == "Chemo") & (pd.to_numeric(tr.START_DATE, errors="coerce") < 0)].PATIENT_ID)
    prior_rad = set(rad[pd.to_numeric(rad.START_DATE, errors="coerce") < 0].PATIENT_ID)
    d = pt[pt.PATIENT_ID.isin(chp)].set_index("PATIENT_ID")
    d["age10"] = (pd.to_numeric(d.CURRENT_AGE_DEID, errors="coerce") - d.OS_MONTHS / 12) / 10
    d["male"] = (d.GENDER == "Male").astype(int)
    d["chemo"] = d.index.isin(prior_chemo).astype(int)
    d["radio"] = d.index.isin(prior_rad).astype(int)
    sets = {"new4": bs[bs.Hugo_Symbol.isin(NEW) & bs.trunc],
            "DNMT3A_chpd": bs[(bs.Hugo_Symbol == "DNMT3A") & (bs.cbp_driver_annotation == "CH-PD")],
            "TET2_chpd": bs[(bs.Hugo_Symbol == "TET2") & (bs.cbp_driver_annotation == "CH-PD")],
            "ASXL1_chpd": bs[(bs.Hugo_Symbol == "ASXL1") & (bs.cbp_driver_annotation == "CH-PD")]}
    for k, x in sets.items():
        d[k] = d.index.isin(set(x.patient)).astype(int)
    d = d[d.age10.notna()]
    rows = []
    for k in sets:
        f = smf.logit(f"{k} ~ age10 + male + chemo + radio", data=d).fit(disp=0)
        ci = f.conf_int().loc["age10"]
        rows.append({"set": k, "carriers": int(d[k].sum()), "or_per_decade": float(np.exp(f.params["age10"])),
                     "lo": float(np.exp(ci[0])), "hi": float(np.exp(ci[1])), "p": float(f.pvalues["age10"]), "n": len(d)})
    age = pd.DataFrame(rows)
    run.table("msk_age_slope_vs_canonical", age, note="MSK-CH x MSK-CHORD: carrier OR per decade, new genes vs canonical CH genes")
    print(age.round(4).to_string(index=False))
