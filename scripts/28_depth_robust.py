"""CHARTER §6.8 (specified 2026-11-29 before this output existed): per-gene carrier-depth control for the 45 genes selected at
all depths (exomes, q < 0.05, >= 5 pLoF singletons).

The decile calibration of 14_calibrated_tests.py is re-run on autosomal, non-segdup singletons whose carrier depth is >= 30
reads (dp_bin >= 6), both classes, offsets re-estimated in that subset. Depth-robust = calibrated selection OR > 1 and
one-sided binomial P < 0.05 at >= 30 reads. Support outside allele balance: genome low-AB test P < 0.05
(gnomad_genomes_gene_lowab) or MSK-CH blood-specific truncating dN/dS q < 0.05. Genes neither depth-robust nor supported
outside allele balance leave the main-figure gene lists (listed in the supplementary table). No gene is added.
Output: table exomes_depth_robust (one row per gene of the 45).
"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import binom
from scipy.special import expit, logit
from rdata.proj import Project

P = Project(__file__)
SEGDUP = P.root / "raw/ucsc/genomicSuperDups.txt.gz"
CONS = P.root / "raw/gnomad/gnomad.v4.1.constraint_metrics.tsv"
PRIOR_N, DP30 = 50, 6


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


with P.run(__file__, params={"depth_min": 30, "offset": "per LOEUF decile, re-estimated at >=30 reads", "robust": "OR>1 and P<0.05",
                             "outside_support": "genome low-AB P<0.05 or MSK truncating q<0.05"}) as run:
    S = rt("gnomad_exomes_singletons")
    run.input("parquet:gnomad_exomes_singletons")
    S = S[(S.ab_bin >= 0) & S.klass.isin(["plof", "syn"]) & ~S.chrom.isin(["chrX", "chrY"])].copy()
    S = S[~segdup_mask(S.chrom.values, S.pos.values.astype(np.int64))]
    S["low"] = S.ab_bin <= 6
    cls = set(rt("classical_ch_genes").gene)
    cons = pd.read_csv(CONS, sep="\t", usecols=["gene", "mane_select", "lof.oe_ci.upper"], low_memory=False)
    cons = cons[cons.mane_select.astype(str).str.lower() == "true"].drop_duplicates("gene")
    dec_of = dict(zip(cons.gene, pd.qcut(cons["lof.oe_ci.upper"], 10, labels=False)))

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
        glob = float(ref.lor_raw.median())
        g["offset"] = g.loeuf_decile.map(lambda d: off.get(d, glob) if pd.notna(d) else glob)
        g["p0"] = expit(logit(g.p_syn_shr) + g.offset)
        g["p_sel"] = [binom.sf(k - 1, n, p) if n > 0 else np.nan for k, n, p in zip(g.k_plof, g.n_plof, g.p0)]
        g["selection_or"] = np.exp(g.lor_raw - g.offset)
        return g

    E = rt("exomes_calibrated_gene_tests")
    run.input("table:exomes_calibrated_gene_tests")
    H = E[(E.q_sel < 0.05) & (E.n_plof >= 5)][["gene", "n_plof", "k_plof", "selection_or", "q_sel", "classical_ch"]]
    d30 = calibrate(S[S.dp_bin >= DP30])[["gene", "n_plof", "k_plof", "n_syn", "k_syn", "selection_or", "p_sel"]]
    d30.columns = ["gene"] + [f"{c}_dp30" for c in d30.columns[1:]]
    lowdp = S[S.klass == "plof"].assign(lt30=lambda x: x.dp_bin < DP30).groupby("gene").lt30.mean().rename("plof_share_depth_lt30")
    gn = rt("gnomad_genomes_gene_lowab")[["gene", "n_ab_plof", "n_low_plof", "or_plof_vs_syn", "p_plof_vs_syn"]]
    dn = rt("msk_ch_dndscv_bloodspecific")[["gene_name", "wnon_cv", "qtrunc_bh"]].rename(columns={"gene_name": "gene"})
    run.input("table:gnomad_genomes_gene_lowab"); run.input("table:msk_ch_dndscv_bloodspecific")
    R = H.merge(d30, on="gene", how="left").merge(lowdp, on="gene", how="left").merge(gn, on="gene", how="left").merge(dn, on="gene", how="left")
    R["depth_robust"] = (R.selection_or_dp30 > 1) & (R.p_sel_dp30 < 0.05)
    R["genome_support"] = R.p_plof_vs_syn < 0.05
    R["msk_support"] = R.qtrunc_bh < 0.05
    R["main_figure"] = R.depth_robust | R.genome_support | R.msk_support
    run.table("exomes_depth_robust", R, note="CHARTER §6.8: the 45 selected genes re-tested on singletons with carrier depth >= 30 reads; support outside allele balance; main-figure inclusion")
    pd.set_option("display.width", 250)
    print(R[["gene", "classical_ch", "n_plof", "plof_share_depth_lt30", "n_plof_dp30", "k_plof_dp30", "selection_or_dp30", "p_sel_dp30",
             "p_plof_vs_syn", "qtrunc_bh", "depth_robust", "main_figure"]].sort_values("p_sel_dp30").round(4).to_string(index=False))
    print(f"depth-robust {int(R.depth_robust.sum())}/45; kept for main figures {int(R.main_figure.sum())}/45; "
          f"novel kept {int((R.main_figure & ~R.classical_ch).sum())}/{int((~R.classical_ch).sum())}")
