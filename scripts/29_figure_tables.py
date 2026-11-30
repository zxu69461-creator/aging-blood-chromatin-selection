"""Figure-ready tables for the main figures (2026-11-29); every number is a re-expression of analyses already specified
(CHARTER §4 and §6) or a published table, nothing is selected on its result.

1 exomes_nonukb_genes: §6.1 per gene for the 45 genes (the non-UKB / UKB calibrations of 26_nonukb_split.py, stored per gene).
2 lawson2025_dndscv: Lawson et al. 2025 Nature (PMID 41062696) Supplementary Table 3 (MOESM5), dNdScv on targeted NanoSeq of
  blood (n = 371) and oral epithelium (n = 1,042), all 239 panel genes; ingested as published.
3 hi3_plof_clinvar_ab: §6.6 extended from four genes to every ClinGen haploinsufficiency-3 gene among the 28 main-figure genes:
  each pLoF allele carried in gnomAD v4.1 exomes, its ClinVar class (2026-11) and its carriers' allele balance and age.
4 exomes_clonal_share: per gene of the 28, the share of truncating singleton carriers in excess of the calibrated germline
  expectation, (p_plof - p0) / (1 - p0), with a 95% interval from the Wilson interval of p_plof (p0 fixed).
Usage: python 29_figure_tables.py DIR [DIR ...]   (re-scan dirs, as for 26_nonukb_split.py)
"""
import glob
import sys
import numpy as np
import pandas as pd
from scipy.stats import binom
from scipy.special import expit, logit
from statsmodels.stats.proportion import proportion_confint
from rdata.proj import Project

P = Project(__file__)
SEGDUP = P.root / "raw/ucsc/genomicSuperDups.txt.gz"
CONS = P.root / "raw/gnomad/gnomad.v4.1.constraint_metrics.tsv"
LAWSON = P.root / "raw/literature/lawson2025_MOESM5_dndscv.xlsx"
CLINVAR = "data/clinvar_variant_summary_202611/variant_summary.txt.gz"
PRIOR_N = 50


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


with P.run(__file__, params={"tables": ["exomes_nonukb_genes", "lawson2025_dndscv", "hi3_plof_clinvar_ab", "exomes_clonal_share"]}) as run:
    E = rt("exomes_calibrated_gene_tests")
    D = rt("exomes_depth_robust")
    run.input("table:exomes_calibrated_gene_tests"); run.input("table:exomes_depth_robust")
    G45 = set(D.gene); MAIN = set(D[D.main_figure].gene)
    cons = pd.read_csv(CONS, sep="\t", usecols=["gene", "mane_select", "lof.oe_ci.upper"], low_memory=False)
    cons = cons[cons.mane_select.astype(str).str.lower() == "true"].drop_duplicates("gene")
    dec_of = dict(zip(cons.gene, pd.qcut(cons["lof.oe_ci.upper"], 10, labels=False)))
    cls = set(rt("classical_ch_genes").gene)

    # 1 non-UKB / UKB per gene
    files = sorted({f for d in sys.argv[1:] for f in glob.glob(f"{d}/**/exomes/chr*.tsv.gz", recursive=True)})
    parts = []
    for f in files:
        x = pd.read_csv(f, sep="\t", usecols=["chrom", "pos", "gene", "cls", "ac", "ac_non_ukb"], dtype=str)
        parts.append(x[(x.ac == "1") & x.cls.isin(["plof", "syn"])])
    R = pd.concat(parts).rename(columns={"cls": "klass"})
    R["non_ukb"] = (R.ac_non_ukb == "1").astype(int)
    agg = R.groupby(["chrom", "pos", "gene", "klass"]).non_ukb.agg(["min", "max"]).reset_index()
    agg = agg[agg["min"] == agg["max"]].rename(columns={"min": "non_ukb"}).drop(columns="max")
    agg["pos"] = agg.pos.astype(np.int64)
    run.input("colab:tthEU1-3 exome re-scan (AC_non_ukb)", note=f"{len(files)} chromosome files")
    S = rt("gnomad_exomes_singletons")
    run.input("parquet:gnomad_exomes_singletons")
    S = S[(S.ab_bin >= 0) & S.klass.isin(["plof", "syn"]) & ~S.chrom.isin(["chrX", "chrY"])].copy()
    S["pos"] = S.pos.astype(np.int64)
    S = S[~segdup_mask(S.chrom.values, S.pos.values)]
    S["low"] = S.ab_bin <= 6
    M = S.merge(agg, on=["chrom", "pos", "gene", "klass"], how="inner")

    def calibrate(s):
        g = s.groupby(["gene", "klass"]).low.agg(["size", "sum"]).unstack("klass").fillna(0)
        g.columns = [f"{'n' if a == 'size' else 'k'}_{b}" for a, b in g.columns]
        g = g.reset_index()
        g["loeuf_decile"] = g.gene.map(dec_of)
        gs = g.k_syn.sum() / g.n_syn.sum()
        g["p_syn_shr"] = (g.k_syn + gs * PRIOR_N) / (g.n_syn + PRIOR_N)
        g["lor_raw"] = np.log(((g.k_plof + .5) / (g.n_plof - g.k_plof + .5)) / (g.p_syn_shr / (1 - g.p_syn_shr)))
        ref = g[(g.n_plof >= 10) & ~g.gene.isin(cls)]
        off = ref.groupby("loeuf_decile").lor_raw.median().to_dict()
        glob_ = float(ref.lor_raw.median())
        g["offset"] = g.loeuf_decile.map(lambda d: off.get(d, glob_) if pd.notna(d) else glob_)
        g["p0"] = expit(logit(g.p_syn_shr) + g.offset)
        g["p_sel"] = [binom.sf(k - 1, n, p) if n > 0 else np.nan for k, n, p in zip(g.k_plof, g.n_plof, g.p0)]
        g["selection_or"] = np.exp(g.lor_raw - g.offset)
        return g

    rows = []
    for sub, s in [("non_ukb", M[M.non_ukb == 1]), ("ukb", M[M.non_ukb == 0])]:
        g = calibrate(s)
        g = g[g.gene.isin(G45)][["gene", "n_plof", "k_plof", "selection_or", "p_sel"]]
        g["subset"] = sub
        rows.append(g)
    NU = pd.concat(rows)
    run.table("exomes_nonukb_genes", NU, note="§6.1 per gene: calibrated selection in non-UKB and UKB carriers, the 45 genes")

    # 2 Lawson 2025 dNdScv (published)
    run.input("lawson2025_nature_MOESM5", path=str(LAWSON), url="https://doi.org/10.1038/s41586-025-09584-y", note="Supplementary Table 3")
    L = []
    for sheet, tissue in [("dNdScv_output_blood", "blood"), ("dNdScv_output_oral_epithelium", "oral_epithelium")]:
        d = pd.read_excel(LAWSON, sheet_name=sheet)[["gene_name", "n_syn", "n_mis", "n_non", "n_spl", "n_ind", "wmis_cv", "wnon_cv",
                                                     "qmis_cv", "qtrunc_cv", "qglobalpos_cv"]]
        d["tissue"] = tissue
        L.append(d)
    L = pd.concat(L).rename(columns={"gene_name": "gene"})
    run.table("lawson2025_dndscv", L, note="Lawson et al. 2025 Nature Supplementary Table 3: dNdScv per gene, blood and oral epithelium NanoSeq (as published)")

    # 3 ClinVar x gnomAD pLoF alleles, ClinGen HI-3 genes among the main-figure genes
    hi = rt("constraint_somatic_corrected")[["gene", "hi"]]
    HI3 = sorted(set(hi[hi.hi == "3"].gene) & MAIN)
    V = rt("gnomad_exomes_plof_variants")
    run.input("parquet:gnomad_exomes_plof_variants")
    V = V[V.gene.isin(HI3)].copy()
    cols = ["GeneSymbol", "ClinicalSignificance", "ReviewStatus", "Assembly", "Chromosome", "PositionVCF", "ReferenceAlleleVCF",
            "AlternateAlleleVCF", "VariationID"]
    run.input("clinvar_variant_summary_2026-11", path=CLINVAR, url="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz")
    cv = pd.read_csv(CLINVAR, sep="\t", usecols=cols, dtype=str, low_memory=False)
    cv = cv[(cv.Assembly == "GRCh38") & cv.GeneSymbol.isin(HI3)].copy()
    cv["chrom"] = "chr" + cv.Chromosome
    cv = cv.rename(columns={"PositionVCF": "pos", "ReferenceAlleleVCF": "ref", "AlternateAlleleVCF": "alt"}).drop_duplicates(["chrom", "pos", "ref", "alt"])
    V["pos"] = V.pos.astype(str)
    m = V.merge(cv[["chrom", "pos", "ref", "alt", "VariationID", "ClinicalSignificance", "ReviewStatus"]], on=["chrom", "pos", "ref", "alt"], how="left")
    ab = np.array(m.ab_hist.str.split("|").tolist(), dtype=int)
    m["n_carriers"] = ab.sum(1); m["n_low"] = ab[:, :7].sum(1); m["n_bal"] = ab[:, 7:13].sum(1)
    sig = m.ClinicalSignificance.fillna("not in ClinVar")
    m["clinvar_class"] = np.select(
        [sig.str.contains("Conflicting", na=False), sig.str.match(r"^(Pathogenic|Likely pathogenic)"),
         sig.str.contains("Uncertain", na=False), sig.str.match(r"^(Benign|Likely benign)"), sig == "not in ClinVar"],
        ["conflicting", "P/LP", "VUS", "B/LB", "not in ClinVar"], default="other")
    keep = ["gene", "chrom", "pos", "ref", "alt", "hgvsp", "csq", "ac", "ab_hist", "age_hist_het", "age_het_gt80", "n_carriers",
            "n_low", "n_bal", "clinvar_class", "ClinicalSignificance", "ReviewStatus", "VariationID"]
    run.table("hi3_plof_clinvar_ab", m[keep], note="pLoF alleles in ClinGen HI-3 main-figure genes carried in gnomAD v4.1 exomes: ClinVar class and carrier allele balance")

    # 4 clonal share per gene (main-figure genes)
    C = E[E.gene.isin(MAIN)][["gene", "n_plof", "k_plof", "p0", "selection_or", "q_sel", "classical_ch"]].copy()
    lo, hi_ = proportion_confint(C.k_plof, C.n_plof, method="wilson")
    C["p_plof"] = C.k_plof / C.n_plof
    f = lambda p: ((p - C.p0) / (1 - C.p0)).clip(lower=0)
    C["clonal_share"], C["clonal_lo"], C["clonal_hi"] = f(C.p_plof), f(lo), f(hi_)
    run.table("exomes_clonal_share", C, note="share of truncating singleton carriers in excess of the calibrated germline expectation (p_plof - p0)/(1 - p0), Wilson 95% interval of p_plof")
    print(NU.pivot(index="gene", columns="subset", values="selection_or").loc[sorted(MAIN)].round(2).to_string())
    print(m.groupby(["gene", "clinvar_class"]).agg(alleles=("pos", "size"), carriers=("n_carriers", "sum"), low=("n_low", "sum")).to_string())
    print(C.sort_values("clonal_share", ascending=False)[["gene", "n_plof", "k_plof", "clonal_share", "clonal_lo", "clonal_hi"]].round(2).to_string(index=False))
