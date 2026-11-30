"""Somatic-corrected germline LoF constraint (sLOEUF) and ClinVar pathogenic alleles carried as blood clones.

Inputs (project DB, written by 12_gnomad_gene_tests.py): gnomad_exomes_gene_lowab, gnomad_exomes_plof_variants (Parquet).
External: gnomAD v4.1 constraint metrics; ClinGen dosage curation (2026-11-12); ClinVar variant_summary (2026-11).

Estimand: f_g = calibrated somatic excess among HC pLoF singletons (14_calibrated_tests.py: (p_plof - p0) / (1 - p0),
p0 = gene's shrunken synonymous low-AB share shifted by the exome-wide pLoF offset), applied only to genes with
q_sel < 0.05 (other genes are left uncorrected so that null noise does not lower every gene's count).
Corrected observed pLoF = gnomAD lof.obs x (1 - f_g); sLOEUF = upper bound of the 90% CI of obs/exp computed with
the same Poisson-grid method gnomAD uses (checked against the published lof.oe_ci.upper).
"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import poisson
from rdata.proj import Project

P = Project(__file__)


def rt(name):
    """read a table or Parquet view from the project database"""
    with P.connect() as con:
        return con.execute(f'select * from "{name}"').df()
CONS = P.root / "raw/gnomad/gnomad.v4.1.constraint_metrics.tsv"
CLINGEN = "data/ClinGen_dosage_GRCh38_202611/ClinGen_gene_curation_list_GRCh38.tsv"
CLINVAR = "data/clinvar_variant_summary_202611/variant_summary.txt.gz"
GRID = np.arange(0, 2.001, 0.001)


def oe_ci(obs, exp, alpha=0.05):
    """gnomAD-style CI: Poisson likelihood of obs over a grid of oe values, normalised to a CDF."""
    if not np.isfinite(exp) or exp <= 0:
        return np.nan, np.nan
    dens = poisson.pmf(np.round(obs), GRID * exp) if float(obs).is_integer() else np.exp(
        obs * np.log(np.maximum(GRID * exp, 1e-300)) - GRID * exp - __import__("math").lgamma(obs + 1))
    cdf = np.cumsum(dens)
    if cdf[-1] <= 0:
        return np.nan, np.nan
    cdf = cdf / cdf[-1]
    lo = GRID[np.searchsorted(cdf, alpha)] if cdf[0] < alpha else 0.0
    hi = GRID[min(np.searchsorted(cdf, 1 - alpha), len(GRID) - 1)]
    return lo, hi


with P.run(__file__, params={"min_plof_carriers": 5, "loeuf_threshold": 0.6, "ci": "90% (gnomAD)"}) as run:
    run.input("gnomad_v4.1_constraint_metrics", path=str(CONS),
              url="https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv")
    run.input("clingen_dosage_2026-11-12", path=CLINGEN, url="https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv")
    run.input("clinvar_variant_summary_2026-11", path=CLINVAR, url="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz")
    w = rt("gnomad_exomes_gene_lowab")
    run.input("table:gnomad_exomes_gene_lowab")
    c = pd.read_csv(CONS, sep="\t", low_memory=False)
    c = c[(c.mane_select.astype(str).str.lower() == "true")].drop_duplicates("gene")
    c = c[["gene", "transcript", "lof.obs", "lof.exp", "lof.oe", "lof.oe_ci.upper", "lof.pLI"]].rename(
        columns={"lof.obs": "obs", "lof.exp": "exp", "lof.oe": "oe", "lof.oe_ci.upper": "loeuf", "lof.pLI": "pli"})
    cal = rt("exomes_calibrated_gene_tests")
    run.input("table:exomes_calibrated_gene_tests")
    d = c.merge(w[["gene", "n_ab_plof", "n_low_plof", "p_low_plof", "p_low_syn"]], on="gene", how="left")
    d = d.merge(cal[["gene", "n_plof", "k_plof", "p0", "somatic_excess", "q_sel", "classical_ch"]], on="gene", how="left")
    d["f_som"] = np.where((d.q_sel < 0.05), d.somatic_excess.fillna(0).clip(0, 1), 0.0)
    d["obs_corr"] = d.obs * (1 - d.f_som)
    # reproduce gnomAD's published LOEUF to validate the CI routine, then apply it to corrected counts
    ci_raw = [oe_ci(o, e) for o, e in zip(d.obs, d.exp)]
    ci_cor = [oe_ci(o, e) for o, e in zip(d.obs_corr, d.exp)]
    d["loeuf_recomputed"] = [x[1] for x in ci_raw]
    d["sloeuf"] = [x[1] for x in ci_cor]
    d["soe"] = d.obs_corr / d.exp
    ok = d.loeuf.notna() & d.loeuf_recomputed.notna()
    agree = float(np.corrcoef(d.loeuf[ok], d.loeuf_recomputed[ok])[0, 1])
    mad = float(np.median(np.abs(d.loeuf[ok] - d.loeuf_recomputed[ok])))
    print(f"LOEUF recomputation vs gnomAD: r={agree:.4f}, median |diff|={mad:.4f}")

    # ClinGen haploinsufficiency
    cg = pd.read_csv(CLINGEN, sep="\t", comment=None, skiprows=5, dtype=str)
    cg.columns = [x.lstrip("#") for x in cg.columns]
    cg = cg[["Gene Symbol", "Haploinsufficiency Score"]].rename(columns={"Gene Symbol": "gene", "Haploinsufficiency Score": "hi"})
    d = d.merge(cg, on="gene", how="left")
    hi3 = d.hi == "3"
    neg = d.hi.isin(["40"])  # dosage sensitivity unlikely
    thr = 0.6
    summ = {
        "loeuf_recomp_r": agree, "loeuf_recomp_median_absdiff": mad,
        "hi3_n": int(hi3.sum()),
        "hi3_loeuf_lt_thr": int((hi3 & (d.loeuf < thr)).sum()),
        "hi3_sloeuf_lt_thr": int((hi3 & (d.sloeuf < thr)).sum()),
        "hi40_n": int(neg.sum()),
        "hi40_loeuf_lt_thr": int((neg & (d.loeuf < thr)).sum()),
        "hi40_sloeuf_lt_thr": int((neg & (d.sloeuf < thr)).sum()),
        "genes_loeuf_ge_thr_to_sloeuf_lt_thr": int(((d.loeuf >= thr) & (d.sloeuf < thr)).sum()),
    }
    rescued = d[hi3 & (d.loeuf >= thr) & (d.sloeuf < thr)].sort_values("loeuf")
    print(summ)
    print(rescued[["gene", "obs", "exp", "loeuf", "sloeuf", "f_som", "n_plof", "q_sel", "pli"]].to_string(index=False))
    run.table("constraint_somatic_corrected", d,
              note="gnomAD v4.1 MANE constraint with somatic-corrected observed pLoF (obs x (1 - excess low-AB share)) and sLOEUF (gnomAD 90% Poisson-grid CI); ClinGen HI score")
    run.table("constraint_somatic_summary", pd.DataFrame([summ]), note="ClinGen HI3 vs HI40 genes below LOEUF 0.6 before/after somatic correction")

    # ClinVar P/LP alleles among gnomAD pLoF SNVs, by allele balance
    L = rt("gnomad_exomes_plof_variants")
    run.input("parquet:gnomad_exomes_plof_variants")
    cols = ["Type", "GeneSymbol", "ClinicalSignificance", "ReviewStatus", "Assembly", "Chromosome", "PositionVCF",
            "ReferenceAlleleVCF", "AlternateAlleleVCF", "VariationID", "PhenotypeList", "OriginSimple"]
    cv = pd.read_csv(CLINVAR, sep="\t", usecols=cols, dtype=str, low_memory=False)
    cv = cv[(cv.Assembly == "GRCh38") & (cv.Type == "single nucleotide variant")]
    plp = cv.ClinicalSignificance.str.contains(r"^(Pathogenic|Likely pathogenic|Pathogenic/Likely pathogenic)", regex=True, na=False)
    cv = cv[plp].copy()
    cv["chrom"] = "chr" + cv.Chromosome
    cv = cv.rename(columns={"PositionVCF": "pos", "ReferenceAlleleVCF": "ref", "AlternateAlleleVCF": "alt"})
    cv = cv.drop_duplicates(["chrom", "pos", "ref", "alt"])
    L["pos"] = L.pos.astype(str)
    m = L.merge(cv[["chrom", "pos", "ref", "alt", "VariationID", "ClinicalSignificance", "ReviewStatus", "PhenotypeList", "OriginSimple"]],
                on=["chrom", "pos", "ref", "alt"], how="inner")
    ab = np.array(m.ab_hist.str.split("|").tolist(), dtype=int)
    m["n_ab"] = ab.sum(1); m["n_low"] = ab[:, :7].sum(1); m["n_bal"] = ab[:, 7:13].sum(1)
    age = np.array(m.age_hist_het.str.split("|").tolist(), dtype=int)
    m["n_age_lt55"] = m.age_het_lt30.astype(int) + age[:, :5].sum(1)
    m["n_age_ge55"] = age[:, 5:].sum(1) + m.age_het_gt80.astype(int)
    m = m.merge(d[["gene", "hi", "p_low_syn", "q_sel", "f_som"]], on="gene", how="left")
    run.table("clinvar_plp_gnomad_plof", m.drop(columns=["ab_hist", "age_hist_het"]),
              note="ClinVar P/LP (GRCh38 SNV, 2026-11) alleles found among gnomAD v4.1 exome HC pLoF SNVs, with carriers by allele balance and age")
    hm = m[m.hi == "3"]
    print("ClinVar P/LP pLoF SNVs in gnomAD exomes:", len(m), "carriers", int(m.n_ab.sum()),
          "| in HI3 genes:", len(hm), "carriers", int(hm.n_ab.sum()), "low-AB", int(hm.n_low.sum()),
          "balanced", int(hm.n_bal.sum()))
