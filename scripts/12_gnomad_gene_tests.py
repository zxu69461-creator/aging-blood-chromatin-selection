"""Per-gene somatic low-allele-balance tests in gnomAD v4.1 (exomes or genomes) from the Colab scan output.

Primary definitions (CHARTER §2/§4, 2026-11-28):
  ultra-rare = AC <= 20, PASS, MANE Select, SNV
  pLoF       = LOFTEE HC with no flags, stop_gained / splice_donor / splice_acceptor
  synonymous = consequence exactly synonymous_variant
  low AB     = heterozygous carriers in allele-balance bins < 0.35 (bins 0-6 of 20)
Singletons (AC = 1) carry one heterozygote, so AB, age and depth bins are joint for that person.

Usage: python 12_gnomad_gene_tests.py <exomes|genomes> <dir with chr*.tsv.gz>
"""
import sys, glob, os
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, binomtest
from rdata.proj import Project

P = Project(__file__)
MODE, SRC = sys.argv[1], sys.argv[2]
USE = ["chrom", "pos", "ref", "alt", "gene", "transcript", "cls", "csq", "lof", "lof_flags", "hgvsp", "protein_pos",
       "cds_pos", "exon", "ac", "an", "nhomalt", "ab_hist", "age_het_lt30", "age_hist_het", "age_het_gt80",
       "dp_hist_alt", "dp_alt_gt100"]
PLOF_SNV_CSQ = ("stop_gained", "splice_donor_variant", "splice_acceptor_variant")


def hist(series, nb):
    a = np.array(series.str.split("|").tolist(), dtype=np.int32)
    assert a.shape[1] == nb, a.shape
    return a


def one_bin(mat):
    """index of the single occupied bin when the row holds exactly one carrier, else -1"""
    tot = mat.sum(1)
    idx = mat.argmax(1)
    idx[tot != 1] = -1
    return idx


def process_chrom(path):
    d = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, usecols=USE)
    d = d[(d.ref.str.len() == 1) & (d.alt.str.len() == 1)].copy()
    # genomes: ~0.1% of sites carry no allele-balance histogram (no adj heterozygous carrier); they cannot be tested
    d = d[d.ab_hist.str.count(r"\|") == 19].copy()
    d["ac"] = d.ac.astype(int)
    d["an"] = pd.to_numeric(d.an, errors="coerce")
    plof = (d.cls == "plof") & (d.lof == "HC") & (d.lof_flags == "") & d.csq.str.contains("|".join(PLOF_SNV_CSQ))
    d["klass"] = np.where(plof, "plof", np.where(d.cls == "syn", "syn", np.where(d.cls == "mis", "mis", "other")))
    d = d[d.klass != "other"]
    # pLoF variants at any AC kept for the constraint / ClinVar layer
    plof_all = d[d.klass == "plof"][["chrom", "pos", "ref", "alt", "gene", "transcript", "csq", "hgvsp", "protein_pos",
                                     "cds_pos", "exon", "ac", "an", "nhomalt", "ab_hist", "age_het_lt30",
                                     "age_hist_het", "age_het_gt80"]].copy()
    u = d[d.ac <= 20].copy()
    ab = hist(u.ab_hist, 20)
    u["n_ab"] = ab.sum(1)
    u["n_low"] = ab[:, :7].sum(1)
    abbins = pd.DataFrame(ab, index=u.index, columns=[f"ab{i:02d}" for i in range(20)])
    g = pd.concat([u[["gene", "klass", "n_ab", "n_low"]], abbins], axis=1).groupby(["gene", "klass"]).sum()
    g["n_var"] = u.groupby(["gene", "klass"]).size()
    # singletons: joint AB / age / depth per carrier
    s = u[u.ac == 1].copy()
    abS = hist(s.ab_hist, 20)
    age = np.column_stack([s.age_het_lt30.astype(int).values, hist(s.age_hist_het, 10), s.age_het_gt80.astype(int).values])
    dp = np.column_stack([hist(s.dp_hist_alt, 20), s.dp_alt_gt100.astype(int).values])
    sing = pd.DataFrame({"gene": s.gene.values, "klass": s.klass.values, "ab_bin": one_bin(abS),
                         "age_bin": one_bin(age), "dp_bin": one_bin(dp), "chrom": s.chrom.values,
                         "pos": s.pos.astype(int).values})
    return g.reset_index(), sing, plof_all


def or_haldane(a, b, c, d):
    return ((a + .5) * (d + .5)) / ((b + .5) * (c + .5))


with P.run(__file__, params={"mode": MODE, "src": SRC, "ultra_rare_max_ac": 20, "low_ab_cut": 0.35}) as run:
    files = sorted(glob.glob(os.path.join(SRC, "chr*.tsv.gz")))
    chroms = [os.path.basename(f).split(".")[0] for f in files]
    expected = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
    missing = [c for c in expected if c not in chroms]
    if missing:
        raise SystemExit(f"missing chromosomes: {missing}")
    G, S, L = [], [], []
    for f in files:
        run.input(f"gnomad_v4.1_{MODE}_scan:{os.path.basename(f)}", path=f)
        g, s, l = process_chrom(f)
        G.append(g); S.append(s); L.append(l)
        print(os.path.basename(f), len(g), len(s), len(l), flush=True)
    G = pd.concat(G).groupby(["gene", "klass"]).sum().reset_index()
    S = pd.concat(S, ignore_index=True)
    L = pd.concat(L, ignore_index=True)

    w = G.pivot(index="gene", columns="klass", values=["n_ab", "n_low", "n_var"]).fillna(0).astype(int)
    w.columns = [f"{a}_{b}" for a, b in w.columns]
    w = w.reset_index()
    for k in ["plof", "syn", "mis"]:
        for c in ["n_ab", "n_low", "n_var"]:
            if f"{c}_{k}" not in w:
                w[f"{c}_{k}"] = 0
    w["p_low_plof"] = w.n_low_plof / w.n_ab_plof.replace(0, np.nan)
    w["p_low_syn"] = w.n_low_syn / w.n_ab_syn.replace(0, np.nan)
    w["p_low_mis"] = w.n_low_mis / w.n_ab_mis.replace(0, np.nan)
    a, b = w.n_low_plof, w.n_ab_plof - w.n_low_plof
    c, d = w.n_low_syn, w.n_ab_syn - w.n_low_syn
    w["or_plof_vs_syn"] = or_haldane(a, b, c, d)
    w["somatic_share_plof"] = ((w.p_low_plof - w.p_low_syn) / (1 - w.p_low_syn)).clip(lower=0)
    pv = []
    for ai, bi, ci, di in zip(a, b, c, d):
        pv.append(fisher_exact([[ai, bi], [ci, di]], alternative="greater")[1] if (ai + bi) > 0 and (ci + di) > 0 else np.nan)
    w["p_plof_vs_syn"] = pv
    test = w.n_ab_plof >= 5
    from statsmodels.stats.multitest import multipletests  # noqa: E402
    w["q_plof_vs_syn"] = np.nan
    w.loc[test & w.p_plof_vs_syn.notna(), "q_plof_vs_syn"] = multipletests(
        w.loc[test & w.p_plof_vs_syn.notna(), "p_plof_vs_syn"], method="fdr_bh")[1]
    run.table(f"gnomad_{MODE}_gene_lowab", w,
              note=f"gnomAD v4.1 {MODE}: per-gene ultra-rare (AC<=20) PASS MANE SNV carriers with AB<0.35, HC pLoF vs synonymous; one-sided Fisher, BH over genes with >=5 pLoF carriers")
    abcols = [f"ab{i:02d}" for i in range(20)]
    run.table(f"gnomad_{MODE}_gene_ab_bins", G[["gene", "klass", "n_var", "n_ab", "n_low"] + abcols],
              note=f"gnomAD v4.1 {MODE}: allele-balance histogram (20 bins of 0.05) summed over ultra-rare carriers per gene and class")
    run.parquet(f"gnomad_{MODE}_singletons", S,
                note=f"gnomAD v4.1 {MODE}: AC=1 PASS MANE SNVs (syn/mis/HC pLoF) with joint AB bin (20 x 0.05), age bin (0:<30, 1-10: 30-80 by 5, 11:>80) and alt-depth bin (0-19: 0-100 by 5, 20:>100); -1 = unknown")
    run.parquet(f"gnomad_{MODE}_plof_variants", L,
                note=f"gnomAD v4.1 {MODE}: all PASS MANE HC no-flag pLoF SNVs (any AC) with AB and age histograms")
    gs = w[test]
    print(f"genes tested {len(gs):,}; q<0.05 {int((gs.q_plof_vs_syn < 0.05).sum())}")
    print("exome-wide syn low-AB share", round(w.n_low_syn.sum() / w.n_ab_syn.sum(), 4))
    show = ["MGA", "ARID2", "ARID1A", "ARID1B", "BICRA", "KMT2C", "ASXL2", "SETD2", "DNMT3A", "TET2", "ASXL1", "RING1", "MAX", "BAP1"]
    print(w[w.gene.isin(show)][["gene", "n_var_plof", "n_ab_plof", "n_low_plof", "p_low_plof", "p_low_syn",
                                "or_plof_vs_syn", "p_plof_vs_syn", "q_plof_vs_syn"]].to_string(index=False))
