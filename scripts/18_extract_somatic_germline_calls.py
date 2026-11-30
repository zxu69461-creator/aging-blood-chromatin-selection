"""Extract gnomAD exome singleton SNVs into two call sets for dN/dS (dndscv, GRCh38 RefCDS):

  somatic  : AC = 1, PASS, SNV, carrier allele balance < 0.20 (AB bins 0-3) and alt-carrier depth >= 30x
             (a germline heterozygote at >= 30x falls below AB 0.20 with probability < 2e-4)
  germline : AC = 1, PASS, SNV, carrier allele balance 0.35-0.65 (bins 7-12)

Both exclude UCSC segmental duplications. A sensitivity somatic set uses AB < 0.25 and depth >= 20x.
Usage: python 18_extract_somatic_germline_calls.py <dir with exome chr*.tsv.gz> <outdir>
"""
import sys, glob, os
import numpy as np
import pandas as pd
from rdata.proj import Project

P = Project(__file__)
SRC, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
SEGDUP = P.root / "raw/ucsc/genomicSuperDups.txt.gz"


def merged_segdups():
    sd = pd.read_csv(SEGDUP, sep="\t", header=None, usecols=[1, 2, 3], names=["c", "s", "e"])
    out = {}
    for c, g in sd.groupby("c"):
        m = []
        for s, e in g.sort_values("s")[["s", "e"]].values:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = np.array(m)
    return out


def in_sd(chrom, pos, sd):
    m = sd.get(chrom)
    if m is None:
        return np.zeros(len(pos), bool)
    p = pos - 1
    i = np.searchsorted(m[:, 0], p, side="right") - 1
    return (i >= 0) & (p < m[np.clip(i, 0, None), 1])


with P.run(__file__, params={"somatic": "AB<0.20 & depth>=30", "somatic_sens": "AB<0.25 & depth>=20", "germline": "0.35<=AB<0.65",
                             "segdup_excluded": True, "unit": "singleton SNV"}) as run:
    sd = merged_segdups()
    sets = {"somatic": [], "somatic_sens": [], "germline": []}
    for f in sorted(glob.glob(os.path.join(SRC, "chr*.tsv.gz"))):
        d = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False,
                        usecols=["chrom", "pos", "ref", "alt", "gene", "cls", "ac", "ab_hist", "dp_hist_alt", "dp_alt_gt100"])
        d = d[(d.ac == "1") & (d.ref.str.len() == 1) & (d.alt.str.len() == 1)]
        if d.empty:
            continue
        ab = np.array(d.ab_hist.str.split("|").tolist(), dtype=int)
        dp = np.column_stack([np.array(d.dp_hist_alt.str.split("|").tolist(), dtype=int), d.dp_alt_gt100.astype(int).values])
        one = (ab.sum(1) == 1) & (dp.sum(1) == 1)
        abb = np.where(one, ab.argmax(1), -1)
        dpb = np.where(one, dp.argmax(1), -1)
        pos = d.pos.astype(np.int64).values
        keep_sd = ~in_sd(d.chrom.iloc[0], pos, sd)
        base = pd.DataFrame({"chr": d.chrom.str.replace("chr", "", regex=False).values, "pos": pos,
                             "ref": d.ref.values, "mut": d.alt.values, "gene": d.gene.values, "cls": d.cls.values})
        sets["somatic"].append(base[one & keep_sd & (abb >= 0) & (abb <= 3) & (dpb >= 6)])
        sets["somatic_sens"].append(base[one & keep_sd & (abb >= 0) & (abb <= 4) & (dpb >= 4)])
        sets["germline"].append(base[one & keep_sd & (abb >= 7) & (abb <= 12)])
        run.input(f"gnomad_v4.1_exomes_scan:{os.path.basename(f)}", path=f)
    summ = []
    for k, v in sets.items():
        x = pd.concat(v, ignore_index=True)
        x.insert(0, "sampleID", [f"{k}_{i}" for i in range(len(x))])
        x.to_csv(os.path.join(OUT, f"calls_{k}.tsv"), sep="\t", index=False)
        summ.append({"set": k, "n_calls": len(x), **{f"n_{c}": int((x.cls == c).sum()) for c in ["syn", "mis", "plof"]}})
        print(k, len(x), x.cls.value_counts().to_dict())
    run.table("gnomad_exomes_callsets_for_dnds", pd.DataFrame(summ),
              note="gnomAD v4.1 exome singleton SNV call sets passed to dndscv: somatic (AB<0.20, >=30x), sensitivity (AB<0.25, >=20x), germline (AB 0.35-0.65); segdups excluded")
