"""CHARTER §4.1 (specified 2026-11-28 before the genome scan finished): replicate the exome-defined gene set in
76,215 gnomAD v4.1 genomes (largely non-overlapping individuals, PCR-free whole-genome sequencing).

Success criteria (as written in CHARTER): pooled pLoF-vs-synonymous low-AB odds ratio in genomes > 1 with P < 0.05, and
per-gene direction concordance > 50% (one-sided sign test). Run for the decile-calibrated (primary) and the global-offset
gene sets, singletons, autosomes, segmental duplications excluded.
Requires: 12_gnomad_gene_tests.py genomes (table gnomad_genomes_singletons) and 14_calibrated_tests.py exomes (both variants).
"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, binomtest
from rdata.proj import Project

P = Project(__file__)


def rt(name):
    with P.connect() as con:
        return con.execute(f'select * from "{name}"').df()


SEGDUP = P.root / "raw/ucsc/genomicSuperDups.txt.gz"


def segdup_mask(chrom, pos):
    sd = pd.read_csv(SEGDUP, sep="\t", header=None, usecols=[1, 2, 3], names=["c", "s", "e"])
    out = np.zeros(len(pos), dtype=bool)
    for c, grp in sd.groupby("c"):
        m = []
        for st, en in grp.sort_values("s")[["s", "e"]].values:
            if m and st <= m[-1][1]:
                m[-1][1] = max(m[-1][1], en)
            else:
                m.append([st, en])
        m = np.array(m)
        sel = chrom == c
        if sel.any():
            p = pos[sel] - 1
            i = np.searchsorted(m[:, 0], p, side="right") - 1
            out[sel] = (i >= 0) & (p < m[np.clip(i, 0, None), 1])
    return out


with P.run(__file__, params={"unit": "singleton", "low_ab": "<0.35", "segdup_excluded": True, "autosomes": True}) as run:
    G = rt("gnomad_genomes_singletons")
    run.input("parquet:gnomad_genomes_singletons")
    G = G[(G.ab_bin >= 0) & G.klass.isin(["plof", "syn"]) & ~G.chrom.isin(["chrX", "chrY"])]
    G = G[~segdup_mask(G.chrom.values, G.pos.values.astype(np.int64))]
    G["low"] = G.ab_bin <= 6
    genome_syn_low = G[G.klass == "syn"].low.mean()
    rows, per = [], []
    for tag, tab in [("decile", "exomes_calibrated_gene_tests"), ("global", "exomes_calibrated_gene_tests_globaloffset")]:
        E = rt(tab)
        run.input(f"table:{tab}")
        novel = set(E[(E.q_sel < 0.05) & (E.n_plof >= 5) & ~E.classical_ch].gene)
        classical = set(E[(E.q_sel < 0.05) & (E.n_plof >= 5) & E.classical_ch].gene)
        for label, gs in [("novel", novel), ("classical", classical)]:
            x = G[G.gene.isin(gs)]
            k, n = int(x[x.klass == "plof"].low.sum()), int((x.klass == "plof").sum())
            ks, ns = int(x[x.klass == "syn"].low.sum()), int((x.klass == "syn").sum())
            orr, p = fisher_exact([[k, n - k], [ks, ns - ks]], alternative="greater") if n and ns else (np.nan, np.nan)
            # per-gene direction: pLoF low-AB share above the gene's own synonymous share (shrunk to genome-wide)
            gg = x.groupby(["gene", "klass"]).low.agg(["sum", "size"]).unstack("klass").fillna(0)
            gg.columns = [f"{a}_{b}" for a, b in gg.columns]
            gg = gg[gg.get("size_plof", 0) >= 1]
            ps = (gg["sum_syn"] + genome_syn_low * 20) / (gg["size_syn"] + 20)
            up = int((gg["sum_plof"] / gg["size_plof"] > ps).sum()); tot = len(gg)
            sign_p = binomtest(up, tot, 0.5, alternative="greater").pvalue if tot else np.nan
            rows.append({"gene_set_def": tag, "set": label, "n_genes": len(gs), "genes_with_genome_plof": tot,
                         "plof_low": k, "plof_n": n, "syn_low": ks, "syn_n": ns, "pooled_or": orr, "pooled_p": p,
                         "genes_up": up, "sign_test_p": sign_p,
                         "criterion_met": bool((orr > 1) and (p < 0.05) and (tot > 0) and (up / tot > 0.5))})
            if tag == "decile" and label == "novel":
                gg = gg.reset_index(); gg["syn_share_shrunk"] = ps.values
                per.append(gg)
    res = pd.DataFrame(rows)
    run.table("genomes_replication", res, note="gnomAD v4.1 genomes: pooled low-AB pLoF vs synonymous singletons for exome-defined gene sets (CHARTER §4.1 criteria)")
    if per:
        run.table("genomes_replication_per_gene", per[0], note="gnomAD v4.1 genomes: per-gene singleton counts for the exome-defined novel set (decile calibration)")
    print(res.to_string(index=False))
    key = ["MGA", "ARID2", "ARID1A", "KMT2C", "NXF1", "NIPBL", "BICRA", "DNMT3A", "TET2", "ASXL1"]
    k2 = G[G.gene.isin(key)].groupby(["gene", "klass"]).low.agg(["sum", "size"]).unstack("klass")
    print(k2.to_string())
