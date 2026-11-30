"""CHARTER §6 items 4a and 6 (specified 2026-11-29 before these outputs existed).

4a gnomAD v4.1 exome singletons (segdups excluded, autosomes, known age): per gene set, logistic regression of
   low-AB (< 0.35) status on age (bin midpoints, per decade) separately for pLoF and synonymous singletons; the age
   gradient attributable to clones = pLoF slope minus synonymous slope. Sets: exome novel set (decile calibration,
   q < 0.05, not classical), the four named genes, DNMT3A, TET2, ASXL1.
6  ClinVar (2026-11, GRCh38, all variant types) pLoF alleles in ARID1A, ARID2, KMT2C, NIPBL that gnomAD v4.1 exomes
   carry, by ClinVar class and carrier allele balance.
"""
import sys
import numpy as np
import pandas as pd
import statsmodels.api as sm
from rdata.proj import Project

P = Project(__file__)
SEGDUP = P.root / "raw/ucsc/genomicSuperDups.txt.gz"
CLINVAR = "data/clinvar_variant_summary_202611/variant_summary.txt.gz"
NEW = ["MGA", "ARID2", "ARID1A", "KMT2C"]
DD = ["ARID1A", "ARID2", "KMT2C", "NIPBL"]
AGE_MID = {0: 27.5, **{i: 30 + 5 * (i - 1) + 2.5 for i in range(1, 11)}, 11: 82.5}


def rt(name):
    with P.connect() as con:
        return con.execute(f'select * from "{name}"').df()


def segdup_mask(chrom, pos):
    sd = pd.read_csv(SEGDUP, sep="\t", header=None, usecols=[1, 2, 3], names=["c", "s", "e"])
    out = np.zeros(len(pos), dtype=bool)
    for c, grp in sd.groupby("c"):
        mm = []
        for st, en in grp.sort_values("s")[["s", "e"]].values:
            if mm and st <= mm[-1][1]:
                mm[-1][1] = max(mm[-1][1], en)
            else:
                mm.append([st, en])
        mm = np.array(mm)
        sel = chrom == c
        if sel.any():
            p = pos[sel] - 1
            i = np.searchsorted(mm[:, 0], p, side="right") - 1
            out[sel] = (i >= 0) & (p < mm[np.clip(i, 0, None), 1])
    return out


def slope(x):
    X = sm.add_constant(x.age10.values)
    f = sm.Logit(x.low.astype(int).values, X).fit(disp=0)
    return f.params[1], f.bse[1]


with P.run(__file__, params={"low_ab": "<0.35", "age_unit": "decade (bin midpoints)", "segdup_excluded": True}) as run:
    G = rt("gnomad_exomes_singletons")
    run.input("parquet:gnomad_exomes_singletons")
    G = G[(G.ab_bin >= 0) & (G.age_bin >= 0) & G.klass.isin(["plof", "syn"]) & ~G.chrom.isin(["chrX", "chrY"])]
    G = G[~segdup_mask(G.chrom.values, G.pos.values.astype(np.int64))].copy()
    G["low"] = G.ab_bin <= 6
    G["age10"] = G.age_bin.map(AGE_MID) / 10
    E = rt("exomes_calibrated_gene_tests")
    run.input("table:exomes_calibrated_gene_tests")
    novel = sorted(set(E[(E.q_sel < 0.05) & (E.n_plof >= 5) & ~E.classical_ch].gene))
    rows = []
    for label, gs in [("novel_set", novel), ("named4", NEW), ("DNMT3A", ["DNMT3A"]), ("TET2", ["TET2"]), ("ASXL1", ["ASXL1"])]:
        x = G[G.gene.isin(gs)]
        p_, s_ = x[x.klass == "plof"], x[x.klass == "syn"]
        bp, sep = slope(p_)
        bs_, ses = slope(s_)
        diff, se = bp - bs_, np.sqrt(sep ** 2 + ses ** 2)
        young, old = p_[p_.age10 < 4.5], p_[p_.age10 >= 7.0]
        rows.append({"set": label, "n_genes": len(gs), "plof_n": len(p_), "syn_n": len(s_),
                     "plof_low_share_lt45": float(young.low.mean()) if len(young) else np.nan,
                     "plof_low_share_ge70": float(old.low.mean()) if len(old) else np.nan,
                     "plof_or_per_decade": float(np.exp(bp)), "syn_or_per_decade": float(np.exp(bs_)),
                     "clonal_or_per_decade": float(np.exp(diff)), "lo": float(np.exp(diff - 1.96 * se)),
                     "hi": float(np.exp(diff + 1.96 * se)),
                     "p": float(2 * (1 - __import__("scipy.stats").stats.norm.cdf(abs(diff / se))))})
    age = pd.DataFrame(rows)
    run.table("gnomad_age_gradient_vs_canonical", age, note="gnomAD exome singletons: age gradient of low-AB share, pLoF minus synonymous, new vs canonical CH genes")
    print(age.round(4).to_string(index=False))

    # 6. ClinVar classes for pLoF alleles in dominant developmental-disorder genes carried in gnomAD exomes
    L = rt("gnomad_exomes_plof_variants")
    run.input("parquet:gnomad_exomes_plof_variants")
    L = L[L.gene.isin(DD)].copy()
    cols = ["Type", "GeneSymbol", "ClinicalSignificance", "ReviewStatus", "Assembly", "Chromosome", "PositionVCF",
            "ReferenceAlleleVCF", "AlternateAlleleVCF", "VariationID", "PhenotypeList"]
    run.input("clinvar_variant_summary_2026-11", path=CLINVAR, url="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz")
    cv = pd.read_csv(CLINVAR, sep="\t", usecols=cols, dtype=str, low_memory=False)
    cv = cv[(cv.Assembly == "GRCh38") & cv.GeneSymbol.isin(DD)].copy()
    cv["chrom"] = "chr" + cv.Chromosome
    cv = cv.rename(columns={"PositionVCF": "pos", "ReferenceAlleleVCF": "ref", "AlternateAlleleVCF": "alt"})
    cv = cv.drop_duplicates(["chrom", "pos", "ref", "alt"])
    L["pos"] = L.pos.astype(str)
    m = L.merge(cv[["chrom", "pos", "ref", "alt", "VariationID", "ClinicalSignificance", "ReviewStatus", "PhenotypeList"]],
                on=["chrom", "pos", "ref", "alt"], how="left")
    ab = np.array(m.ab_hist.str.split("|").tolist(), dtype=int)
    m["n_carriers"] = ab.sum(1); m["n_low"] = ab[:, :7].sum(1); m["n_bal"] = ab[:, 7:13].sum(1)
    age = np.array(m.age_hist_het.str.split("|").tolist(), dtype=int)
    m["n_age_ge60"] = age[:, 6:].sum(1) + m.age_het_gt80.astype(int)
    sig = m.ClinicalSignificance.fillna("not in ClinVar")
    m["clinvar_class"] = np.select(
        [sig.str.contains("Conflicting", na=False), sig.str.match(r"^(Pathogenic|Likely pathogenic)"),
         sig.str.contains("Uncertain", na=False), sig.str.match(r"^(Benign|Likely benign)"), sig == "not in ClinVar"],
        ["conflicting", "P/LP", "VUS", "B/LB", "not in ClinVar"], default="other")
    m["all_low_ab"] = (m.n_low == m.n_carriers) & (m.n_carriers > 0)
    keep = ["gene", "chrom", "pos", "ref", "alt", "hgvsp", "csq", "ac", "n_carriers", "n_low", "n_bal", "n_age_ge60",
            "clinvar_class", "ClinicalSignificance", "ReviewStatus", "VariationID", "PhenotypeList", "all_low_ab"]
    run.table("dd_gene_plof_clinvar_ab", m[keep], note="pLoF alleles in ARID1A, ARID2, KMT2C, NIPBL carried in gnomAD v4.1 exomes, with ClinVar class (2026-11) and carrier allele balance")
    summ = m.groupby(["gene", "clinvar_class"]).agg(alleles=("pos", "size"), carriers=("n_carriers", "sum"),
                                                     low=("n_low", "sum"), bal=("n_bal", "sum"),
                                                     alleles_all_low=("all_low_ab", "sum")).reset_index()
    run.table("dd_gene_plof_clinvar_summary", summ, note="summary of dd_gene_plof_clinvar_ab by gene and ClinVar class")
    print(summ.to_string(index=False))
    show = m[m.clinvar_class.isin(["B/LB", "VUS", "conflicting"]) & m.all_low_ab]
    print(show[["gene", "hgvsp", "ac", "n_carriers", "n_low", "n_age_ge60", "ClinicalSignificance", "ReviewStatus", "VariationID"]].to_string(index=False))
