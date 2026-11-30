"""CHARTER §4.3: UKB (Bernstein 2024, 200,618 whole-blood exomes) dN/dS direction for the gnomAD-discovered
novel gene set versus size-matched random genes. UKB overlaps the gnomAD v4 exome UKB subset, so this is a
concordance check, not an independent replication.

Usage: python 15_ukb_concordance.py <Bernstein 2024 Supplementary Tables xlsx>
"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, binomtest
from rdata.proj import Project

P = Project(__file__)


def rt(name):
    """read a table or Parquet view from the project database"""
    with P.connect() as con:
        return con.execute(f'select * from "{name}"').df()
XL = sys.argv[1]
ALIAS = {"MLL": "KMT2A", "MLL2": "KMT2D", "MLL3": "KMT2C"}
with P.run(__file__, params={"novel_def": "gnomAD exomes calibrated singleton test q<0.05, >=5 pLoF singletons, not in Bernstein 74-gene classical list",
                             "random_matches": 1000, "seed": 20261128}) as run:
    run.input("bernstein2024_supp_tables", path=XL, url="https://doi.org/10.1038/s41588-024-01755-1",
              note="Supplementary Table 2 (dndscv per gene) and Table 3 (74 classical CH genes)")
    x = pd.ExcelFile(XL)
    cls = set(ALIAS.get(g, g) for g in x.parse("Table S3").iloc[:, 0].astype(str))
    s2 = x.parse("Table S2", header=0)
    s2 = s2.rename(columns={"gene_name": "gene"})
    s2 = s2[["gene", "n_syn", "n_mis", "n_non", "n_spl", "n_ind", "wnon_cv", "wind_cv", "ptrunc_cv", "pind_cv"]]
    w = rt("exomes_calibrated_gene_tests").rename(columns={"n_plof": "n_ab_plof"})
    run.input("table:exomes_calibrated_gene_tests")
    novel = w[(w.q_sel < 0.05) & (w.n_ab_plof >= 5) & ~w.classical_ch].gene
    m = s2.merge(w[["gene", "n_ab_plof", "classical_ch"]], on="gene", how="inner")
    m["log_wtrunc"] = np.log2((m.wnon_cv.fillna(0) + m.wind_cv.fillna(0)) / 2 + 0.05)
    m["novel"] = m.gene.isin(novel)
    a = m[m.novel]
    pool = m[~m.novel & ~m.classical_ch]
    # size-matched random sets by pLoF carrier count decile
    m["dec"] = pd.qcut(m.n_ab_plof.rank(method="first"), 10, labels=False)
    rng = np.random.default_rng(20261128)
    null = []
    for _ in range(1000):
        pick = []
        for dct, k in a.merge(m[["gene", "dec"]], on="gene").dec.value_counts().items():
            cand = pool.merge(m[["gene", "dec"]], on="gene")
            cand = cand[cand.dec == dct]
            pick.append(cand.sample(min(k, len(cand)), random_state=int(rng.integers(1_000_000_000))).log_wtrunc)
        null.append(pd.concat(pick).median())
    obs = a.log_wtrunc.median()
    p_emp = (1 + sum(n >= obs for n in null)) / 1001
    mw = mannwhitneyu(a.log_wtrunc, pool.log_wtrunc, alternative="greater")
    pos = (a.ptrunc_cv < 0.05).sum()
    res = pd.DataFrame([{"n_novel": len(a), "median_log2_wtrunc_novel": obs,
                         "median_log2_wtrunc_null": float(np.median(null)), "p_empirical": p_emp,
                         "mw_p": mw.pvalue, "n_novel_ptrunc_lt_0.05": int(pos),
                         "binom_p_vs_5pct": binomtest(int(pos), len(a), 0.05, alternative="greater").pvalue}])
    run.table("ukb_concordance_novel_set", res, note="UKB 200k (Bernstein 2024) truncating dN/dS for gnomAD-novel CH genes vs size-matched random genes")
    run.table("ukb_dnds_novel_genes", a.sort_values("ptrunc_cv"), note="Bernstein 2024 per-gene dndscv for gnomAD-novel CH genes")
    print(res.to_string(index=False))
    print(a.sort_values("ptrunc_cv").head(25)[["gene", "n_non", "n_spl", "n_ind", "n_syn", "wnon_cv", "wind_cv", "ptrunc_cv", "pind_cv"]].to_string(index=False))
