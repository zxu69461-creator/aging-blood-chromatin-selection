"""Calibrated per-gene test of somatic selection on singletons, plus CHARTER §4.4 (depth) and §4.5 (age).

Why: in gnomAD exomes the typical gene already shows more low-AB carriers among pLoF than synonymous SNVs
(median OR ~1.5, a technical offset), and carriers of one variant are not independent. So the unit is the
singleton (AC = 1: one variant, one person, joint AB/age/depth), and each gene's pLoF low-AB share is tested
against its own synonymous share shifted by the offset of genes with similar germline LoF constraint (gnomAD LOEUF
decile; estimated from genes not on the classical CH list). Constrained genes carry few germline pLoF alleles, so any
somatic allele is a larger share of their pLoF carriers; the decile offset absorbs that.

Primary analysis excludes singletons inside UCSC hg38 segmental duplications (genomicSuperDups), where mis-mapped
reads lower allele balance; `--keep-segdup` reruns without that filter as a sensitivity analysis (tables suffixed _withsegdup).

Usage: python 14_calibrated_tests.py <exomes|genomes> [--keep-segdup]
"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import binom, fisher_exact
from scipy.special import expit, logit
from statsmodels.stats.multitest import multipletests
from rdata.proj import Project

P = Project(__file__)


def rt(name):
    """read a table or Parquet view from the project database"""
    with P.connect() as con:
        return con.execute(f'select * from "{name}"').df()
MODE = sys.argv[1]
KEEP_SEGDUP = "--keep-segdup" in sys.argv
SUF = "_withsegdup" if KEEP_SEGDUP else ""
SEGDUP = P.root / "raw/ucsc/genomicSuperDups.txt.gz"
CONS = P.root / "raw/gnomad/gnomad.v4.1.constraint_metrics.tsv"
GLOBAL_OFFSET = "--global-offset" in sys.argv
if GLOBAL_OFFSET:
    SUF += "_globaloffset"


def segdup_mask(chrom, pos):
    sd = pd.read_csv(SEGDUP, sep="\t", header=None, usecols=[1, 2, 3], names=["c", "s", "e"])
    out = np.zeros(len(pos), dtype=bool)
    for c, grp in sd.groupby("c"):
        iv = grp.sort_values("s")[["s", "e"]].values
        merged = []
        for st, en in iv:
            if merged and st <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], en)
            else:
                merged.append([st, en])
        m = np.array(merged)
        sel = (chrom == c)
        if not sel.any():
            continue
        p = pos[sel] - 1  # 0-based
        i = np.searchsorted(m[:, 0], p, side="right") - 1
        out[sel] = (i >= 0) & (p < m[np.clip(i, 0, None), 1])
    return out
LOW = 6          # ab_bin <= 6  -> AB < 0.35
BAL = (7, 12)    # 0.35 <= AB < 0.65
AGE65 = 8        # age_bin >= 8 -> >= 65 y
DP30 = 6         # dp_bin >= 6 -> alt-carrier depth >= 30
PRIOR_N = 50

with P.run(__file__, params={"mode": MODE, "segdup_filter": not KEEP_SEGDUP, "unit": "singleton (AC=1)", "low_ab": "<0.35", "offset": ("global" if GLOBAL_OFFSET else "per gnomAD LOEUF decile") + ": median log OR over non-classical autosomal genes with >=10 pLoF singletons",
                             "syn_shrinkage_prior_n": PRIOR_N, "depth_min": 30, "age_old": ">=65"}) as run:
    S = rt(f"gnomad_{MODE}_singletons")
    run.input(f"parquet:gnomad_{MODE}_singletons")
    cls = set(rt("classical_ch_genes").gene)
    S = S[(S.ab_bin >= 0) & S.klass.isin(["plof", "syn"])]
    S["segdup"] = segdup_mask(S.chrom.values, S.pos.values.astype(np.int64))
    run.input("ucsc_hg38_genomicSuperDups", path=str(SEGDUP), url="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/genomicSuperDups.txt.gz")
    print(f"singletons in segmental duplications: {S.segdup.mean():.3%}")
    if not KEEP_SEGDUP:
        S = S[~S.segdup]
    S["auto"] = ~S.chrom.isin(["chrX", "chrY"])
    S["low"] = S.ab_bin <= LOW

    def gene_counts(s):
        g = s.groupby(["gene", "klass"]).agg(n=("low", "size"), k=("low", "sum")).unstack("klass").fillna(0)
        g.columns = [f"{a}_{b}" for a, b in g.columns]
        for c in ["n_plof", "k_plof", "n_syn", "k_syn"]:
            if c not in g:
                g[c] = 0
        return g.reset_index()

    cons = pd.read_csv(CONS, sep="\t", usecols=["gene", "mane_select", "lof.oe_ci.upper"], low_memory=False)
    cons = cons[cons.mane_select.astype(str).str.lower() == "true"].drop_duplicates("gene")
    run.input("gnomad_v4.1_constraint_metrics", path=str(CONS))
    dec_of = dict(zip(cons.gene, pd.qcut(cons["lof.oe_ci.upper"], 10, labels=False)))

    def calibrated(s, offset=None):
        g = gene_counts(s)
        g["loeuf_decile"] = g.gene.map(dec_of)
        glob_syn = g.k_syn.sum() / g.n_syn.sum()
        a0, b0 = glob_syn * PRIOR_N, (1 - glob_syn) * PRIOR_N
        g["p_syn_shr"] = (g.k_syn + a0) / (g.n_syn + a0 + b0)
        g["p_plof"] = g.k_plof / g.n_plof.replace(0, np.nan)
        g["lor_raw"] = np.log(((g.k_plof + .5) / (g.n_plof - g.k_plof + .5)) / (g.p_syn_shr / (1 - g.p_syn_shr)))
        if offset is None:
            ref = g[(g.n_plof >= 10) & ~g.gene.isin(cls)]
            glob = float(ref.lor_raw.median())
            if GLOBAL_OFFSET:
                offset = {"global": glob}
            else:
                offset = ref.groupby("loeuf_decile").lor_raw.median().to_dict()
                offset["global"] = glob
        g["offset"] = g.loeuf_decile.map(lambda x: offset.get(x, offset["global"]) if pd.notna(x) else offset["global"]) if not GLOBAL_OFFSET else offset["global"]
        g["p0"] = expit(logit(g.p_syn_shr) + g.offset)
        g["p_sel"] = [binom.sf(k - 1, n, p) if n > 0 else np.nan for k, n, p in zip(g.k_plof, g.n_plof, g.p0)]
        g["selection_or"] = np.exp(g.lor_raw - g.offset)
        g["somatic_excess"] = ((g.p_plof - g.p0) / (1 - g.p0)).clip(lower=0)
        t = g.n_plof >= 5
        g["q_sel"] = np.nan
        g.loc[t, "q_sel"] = multipletests(g.loc[t, "p_sel"], method="fdr_bh")[1]
        g["classical_ch"] = g.gene.isin(cls)
        return g, offset

    A = S[S.auto]
    g, off = calibrated(A)
    tested = g[g.n_plof >= 5]
    nonc = tested[~tested.classical_ch]
    lam = float(np.median(-np.log10(nonc.p_sel.clip(1e-300))) / -np.log10(0.5))
    novel = tested[(tested.q_sel < 0.05) & ~tested.classical_ch].gene
    known_hit = tested[(tested.q_sel < 0.05) & tested.classical_ch].gene
    print(f"{MODE}: offsets OR {dict((k, round(float(np.exp(v)),2)) for k, v in off.items())}; genes tested {len(tested)}; q<0.05 {int((tested.q_sel<0.05).sum())} "
          f"(classical {len(known_hit)}/{int(tested.classical_ch.sum())}, novel {len(novel)}); median -log10P ratio {lam:.2f}")
    run.table(f"{MODE}_calibrated_gene_tests{SUF}", g,
              note=f"gnomAD v4.1 {MODE} autosomal singletons: pLoF low-AB (<0.35) share vs gene's shrunken synonymous share shifted by exome-wide offset; one-sided binomial; BH over genes with >=5 pLoF singletons")

    # depth control (CHARTER §4.4): carriers with depth >= 30x, same offset re-estimated
    gd, offd = calibrated(A[A.dp_bin >= DP30])
    # age (CHARTER §4.5): novel genes, low-AB pLoF singletons vs balanced synonymous singletons in the same genes
    ns = A[A.gene.isin(novel) & (A.age_bin >= 0)]
    lowp = ns[(ns.klass == "plof") & ns.low]
    balsyn = ns[(ns.klass == "syn") & ns.ab_bin.between(*BAL)]
    a1, b1 = int((lowp.age_bin >= AGE65).sum()), int((lowp.age_bin < AGE65).sum())
    c1, d1 = int((balsyn.age_bin >= AGE65).sum()), int((balsyn.age_bin < AGE65).sum())
    or_age, p_age = fisher_exact([[a1, b1], [c1, d1]], alternative="greater")
    # age distribution table for the figure
    def agedist(x):
        return x.age_bin.value_counts().reindex(range(12), fill_value=0)
    ad = pd.DataFrame({"age_bin": range(12), "lowab_plof_novel": agedist(lowp).values, "balanced_syn_novel": agedist(balsyn).values,
                       "balanced_plof_novel": agedist(ns[(ns.klass == "plof") & ns.ab_bin.between(*BAL)]).values,
                       "lowab_syn_novel": agedist(ns[(ns.klass == "syn") & ns.low]).values})
    run.table(f"{MODE}_age_bins_novel{SUF}", ad, note="Singleton carriers by age bin (0:<30, 1-10: 30-80 by 5 y, 11:>80) in the novel gene set, by class and AB")
    # gene-set pooled OR for novel set at all depths and at >=30x
    def pooled(gt, s):
        x = s[s.gene.isin(novel)]
        k, n = x[x.klass == "plof"].low.sum(), (x.klass == "plof").sum()
        ks, ns_ = x[x.klass == "syn"].low.sum(), (x.klass == "syn").sum()
        return fisher_exact([[k, n - k], [ks, ns_ - ks]], alternative="greater"), k, n, ks, ns_
    (or_all, p_all), *c_all = pooled(g, A)
    (or_dp, p_dp), *c_dp = pooled(gd, A[A.dp_bin >= DP30])
    summ = pd.DataFrame([{
        "mode": MODE, "offset_or_global": float(np.exp(off["global"])), "offset_by_decile": str({k: round(float(np.exp(v)), 2) for k, v in off.items()}), "genes_tested": len(tested),
        "q05_total": int((tested.q_sel < 0.05).sum()), "q05_classical": len(known_hit),
        "classical_tested": int(tested.classical_ch.sum()), "q05_novel": len(novel), "lambda_nonclassical": lam,
        "novel_pooled_or_all_depth": or_all, "novel_pooled_p_all_depth": p_all,
        "novel_pooled_or_dp30": or_dp, "novel_pooled_p_dp30": p_dp, "offset_or_dp30_global": float(np.exp(offd["global"])),
        "age_or_ge65_lowplof_vs_balsyn": or_age, "age_p": p_age,
        "age_counts": f"{a1}/{a1+b1} vs {c1}/{c1+d1}"}])
    run.table(f"{MODE}_calibrated_summary{SUF}", summ, note="calibration offset, discovery counts, depth control and singleton age test (CHARTER §4.4–4.5)")
    print(summ.T.to_string())
    show = ["MGA", "ARID2", "ARID1A", "ARID1B", "BICRA", "BICRAL", "KMT2C", "KMT2B", "ASXL2", "SETD2", "NIPBL", "BRD4",
            "PCGF6", "AEBP2", "NXF1", "PRKDC", "DNMT3A", "TET2", "ASXL1", "RING1", "MAX", "BAP1", "E2F6", "SMARCA4", "PBRM1"]
    print(g[g.gene.isin(show)][["gene", "n_plof", "k_plof", "p_plof", "p0", "selection_or", "p_sel", "q_sel", "classical_ch"]]
          .sort_values("p_sel").to_string(index=False))
    print("novel genes (top 60):", ", ".join(tested[tested.gene.isin(novel)].sort_values("p_sel").gene.head(60)))
