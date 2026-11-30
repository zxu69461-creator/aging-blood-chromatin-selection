"""CHARTER §6.1 (specified 2026-11-29 before the output existed): is the exome signal present in carriers outside UK Biobank?

The exome re-scan (Colab jobs tthEU1-3, parser with AC_non_ukb) gives, for each singleton, whether its single carrier is in
the non-UKB subset (AC_non_ukb = 1) or in UKB (AC_non_ukb = 0). Singletons are matched to table gnomad_exomes_singletons
on chrom/pos/gene/class (positions with conflicting status between alleles are dropped). Within each subset the decile
calibration of 14_calibrated_tests.py is re-estimated (shrunken synonymous share, LOEUF-decile offset from non-classical
genes), and the exome-defined novel set (q < 0.05, not classical) is tested as a pool.
Success: pooled calibrated OR > 1 with P < 0.05 in non-UKB carriers alone.
Usage: python 26_nonukb_split.py DIR [DIR ...]   (each DIR holds exomes/chr*.tsv.gz from the re-scan)
"""
import glob
import sys
import numpy as np
import pandas as pd
from scipy.stats import binom, norm
from scipy.special import expit, logit
from rdata.proj import Project

P = Project(__file__)
SEGDUP = P.root / "raw/ucsc/genomicSuperDups.txt.gz"
CONS = P.root / "raw/gnomad/gnomad.v4.1.constraint_metrics.tsv"
PRIOR_N = 50
NAMED = ["MGA", "ARID2", "ARID1A", "KMT2C", "NXF1", "NIPBL"]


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


files = sorted({f for d in sys.argv[1:] for f in glob.glob(f"{d}/**/exomes/chr*.tsv.gz", recursive=True)})
chroms = {f.split("/")[-1].split(".")[0] for f in files}
need = {f"chr{i}" for i in range(1, 23)}
if not need <= chroms:
    raise SystemExit(f"missing re-scan chromosomes: {sorted(need - chroms)}")

with P.run(__file__, params={"unit": "singleton", "low_ab": "<0.35", "segdup_excluded": True, "autosomes": True,
                             "offset": "per LOEUF decile, re-estimated within subset", "files": len(files)}) as run:
    parts = []
    for f in files:
        x = pd.read_csv(f, sep="\t", usecols=["chrom", "pos", "gene", "cls", "ac", "ac_non_ukb"], dtype=str)
        x = x[(x.ac == "1") & x.cls.isin(["plof", "syn"])]
        parts.append(x)
    R = pd.concat(parts)
    R["non_ukb"] = (R.ac_non_ukb == "1").astype(int)
    R = R.rename(columns={"cls": "klass"})
    agg = R.groupby(["chrom", "pos", "gene", "klass"]).non_ukb.agg(["min", "max"]).reset_index()
    agg = agg[agg["min"] == agg["max"]].rename(columns={"min": "non_ukb"}).drop(columns="max")
    agg["pos"] = agg.pos.astype(np.int64)
    S = rt("gnomad_exomes_singletons")
    run.input("parquet:gnomad_exomes_singletons")
    run.input("colab:tthEU1-3 exome re-scan (AC_non_ukb)", note=f"{len(files)} chromosome files")
    S = S[(S.ab_bin >= 0) & S.klass.isin(["plof", "syn"]) & ~S.chrom.isin(["chrX", "chrY"])].copy()
    S["pos"] = S.pos.astype(np.int64)
    S = S[~segdup_mask(S.chrom.values, S.pos.values)]
    n0 = len(S)
    S = S.merge(agg, on=["chrom", "pos", "gene", "klass"], how="inner")
    print(f"singletons matched {len(S):,}/{n0:,}; non-UKB share {S.non_ukb.mean():.3f}")
    S["low"] = S.ab_bin <= 6
    cls = set(rt("classical_ch_genes").gene)
    cons = pd.read_csv(CONS, sep="\t", usecols=["gene", "mane_select", "lof.oe_ci.upper"], low_memory=False)
    cons = cons[cons.mane_select.astype(str).str.lower() == "true"].drop_duplicates("gene")
    dec_of = dict(zip(cons.gene, pd.qcut(cons["lof.oe_ci.upper"], 10, labels=False)))
    E = rt("exomes_calibrated_gene_tests")
    run.input("table:exomes_calibrated_gene_tests")
    novel = set(E[(E.q_sel < 0.05) & (E.n_plof >= 5) & ~E.classical_ch].gene)
    classical = set(E[(E.q_sel < 0.05) & (E.n_plof >= 5) & E.classical_ch].gene)

    def calibrate(s):
        g = s.groupby(["gene", "klass"]).agg(n=("low", "size"), k=("low", "sum")).unstack("klass").fillna(0)
        g.columns = [f"{a}_{b}" for a, b in g.columns]
        g = g.reset_index()
        g["loeuf_decile"] = g.gene.map(dec_of)
        gs = g.k_syn.sum() / g.n_syn.sum()
        g["p_syn_shr"] = (g.k_syn + gs * PRIOR_N) / (g.n_syn + PRIOR_N)
        g["lor_raw"] = np.log(((g.k_plof + .5) / (g.n_plof - g.k_plof + .5)) / (g.p_syn_shr / (1 - g.p_syn_shr)))
        ref = g[(g.n_plof >= 10) & ~g.gene.isin(cls)]
        off = ref.groupby("loeuf_decile").lor_raw.median().to_dict()
        glob_off = float(ref.lor_raw.median())
        g["offset"] = g.loeuf_decile.map(lambda d: off.get(d, glob_off) if pd.notna(d) else glob_off)
        g["p0"] = expit(logit(g.p_syn_shr) + g.offset)
        g["p_sel"] = [binom.sf(k - 1, n, p) if n > 0 else np.nan for k, n, p in zip(g.k_plof, g.n_plof, g.p0)]
        g["selection_or"] = np.exp(g.lor_raw - g.offset)
        return g

    rows, per = [], []
    for sub, s in [("non_ukb", S[S.non_ukb == 1]), ("ukb", S[S.non_ukb == 0]), ("all_matched", S)]:
        g = calibrate(s)
        for label, gs in [("novel", novel), ("classical", classical)]:
            x = g[g.gene.isin(gs) & (g.n_plof > 0)]
            K, N = x.k_plof.sum(), x.n_plof.sum()
            Ex, V = (x.n_plof * x.p0).sum(), (x.n_plof * x.p0 * (1 - x.p0)).sum()
            z = (K - Ex) / np.sqrt(V)
            por = np.exp(logit(K / N) - logit(Ex / N))
            rows.append({"subset": sub, "set": label, "genes_with_plof": len(x), "plof_singletons": int(N),
                         "plof_low": int(K), "expected_low": float(Ex), "pooled_calibrated_or": float(por),
                         "z": float(z), "p_one_sided": float(norm.sf(z)),
                         "criterion_met": bool(sub == "non_ukb" and label == "novel" and por > 1 and norm.sf(z) < 0.05)})
        y = g[g.gene.isin(NAMED)][["gene", "n_plof", "k_plof", "n_syn", "k_syn", "selection_or", "p_sel"]].copy()
        y["subset"] = sub
        per.append(y)
    res = pd.DataFrame(rows)
    run.table("exomes_nonukb_split", res, note="gnomAD v4.1 exomes: exome-defined gene sets tested separately in non-UKB and UKB carriers (singletons, decile calibration re-estimated per subset)")
    per = pd.concat(per)
    run.table("exomes_nonukb_split_named", per, note="named genes by carrier subset (non-UKB / UKB)")
    print(res.round(4).to_string(index=False))
    print(per.round(4).to_string(index=False))
