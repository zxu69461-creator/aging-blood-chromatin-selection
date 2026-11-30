"""Genome replication against a constraint-matched null (additional analysis, 2026-11-29, written after the prespecified
§4.1 output: pooled OR 4.96, P 2e-13, but per-gene concordance 16/32 = 50%, so the prespecified criterion was not met).

Why: the prespecified statistic (pooled pLoF-vs-synonymous low-AB OR) is not calibrated for germline constraint — in
constrained genes, rare germline pLoF alleles are depleted, so even unselected genes show a raised low-AB share among
pLoF carriers. Here the same statistic is compared with 2,000 random gene sets drawn gene-for-gene from the same gnomAD
LOEUF decile among genes that were not significant in exomes (q >= 0.05) and are not on the classical list.
Genomes: singletons, autosomes, segmental duplications excluded, low AB < 0.35.
"""
import sys
import numpy as np
import pandas as pd
from rdata.proj import Project

P = Project(__file__)
SEGDUP = P.root / "raw/ucsc/genomicSuperDups.txt.gz"
N_NULL = 2000
NAMED = ["MGA", "ARID2", "ARID1A", "KMT2C"]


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


def pooled_or(c):
    k, n, ks, ns = c.k_plof.sum(), c.n_plof.sum(), c.k_syn.sum(), c.n_syn.sum()
    return ((k + .5) / (n - k + .5)) / ((ks + .5) / (ns - ks + .5)), int(k), int(n)


with P.run(__file__, params={"null_sets": N_NULL, "matching": "gene-for-gene LOEUF decile", "seed": 20261129,
                             "null_pool": "exome q>=0.05, not classical"}) as run:
    G = rt("gnomad_genomes_singletons")
    run.input("parquet:gnomad_genomes_singletons")
    G = G[(G.ab_bin >= 0) & G.klass.isin(["plof", "syn"]) & ~G.chrom.isin(["chrX", "chrY"])].copy()
    G = G[~segdup_mask(G.chrom.values, G.pos.values.astype(np.int64))]
    G["low"] = G.ab_bin <= 6
    c = G.groupby(["gene", "klass"]).low.agg(["sum", "size"]).unstack("klass").fillna(0)
    c.columns = [f"{'k' if a == 'sum' else 'n'}_{b}" for a, b in c.columns]
    c = c.reset_index()
    E = rt("exomes_calibrated_gene_tests")
    run.input("table:exomes_calibrated_gene_tests")
    E = E[E.n_plof >= 5]
    c = c.merge(E[["gene", "loeuf_decile", "q_sel", "classical_ch"]], on="gene", how="inner")
    c = c[c.loeuf_decile.notna()]
    pool = c[(c.q_sel >= 0.05) & ~c.classical_ch]
    by_dec = {d: g.index.values for d, g in pool.groupby("loeuf_decile")}
    rng = np.random.default_rng(20261129)
    sets = {"novel": c[(c.q_sel < 0.05) & ~c.classical_ch], "classical": c[(c.q_sel < 0.05) & c.classical_ch],
            "named4": c[c.gene.isin(NAMED)]}
    rows, draws = [], []
    for label, s in sets.items():
        obs, k, n = pooled_or(s)
        null = np.empty(N_NULL)
        decs = s.loeuf_decile.values
        for i in range(N_NULL):
            idx = [rng.choice(by_dec[d]) for d in decs]
            null[i] = pooled_or(pool.loc[idx])[0]
        draws.append(pd.DataFrame({"set": label, "draw": np.arange(N_NULL), "null_or": null}))
        rows.append({"set": label, "genes": len(s), "plof_singletons": n, "plof_low": k, "observed_or": float(obs),
                     "null_median_or": float(np.median(null)), "null_q95_or": float(np.quantile(null, .95)),
                     "or_ratio_to_null": float(obs / np.median(null)),
                     "p_empirical": float((1 + (null >= obs).sum()) / (N_NULL + 1))})
    res = pd.DataFrame(rows)
    run.table("genomes_replication_matched_null", res, note="gnomAD v4.1 genomes: pooled low-AB OR for exome-defined gene sets vs 2,000 LOEUF-decile-matched null gene sets (additional analysis)")
    run.table("genomes_replication_null_draws", pd.concat(draws), note="the 2,000 LOEUF-matched null gene sets of genomes_replication_matched_null (same seed), for the figure")
    print(res.round(4).to_string(index=False))
