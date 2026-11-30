"""Colab job: scan gnomAD v4.1 sites VCFs (exomes: full stream; genomes: MANE coding regions only) with
gnomad_vcf_parse.py and write per-variant tables (syn / mis / pLoF) as Parquet.

Args: --mode exomes|genomes  [--workers 8]  [--chroms chr21,chr22]
Inputs ($IN_DIR): gnomad_vcf_parse.py
Outputs ($OUT_DIR): <mode>/chrN.tsv.gz, <mode>_variants.parquet, <mode>_scan_log.json
"""
import argparse, glob, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed

IN = os.environ["IN_DIR"]
OUT = os.environ["OUT_DIR"]
BASE = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf"
MANE_GTF = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.4/MANE.GRCh38.v1.4.ensembl_genomic.gtf.gz"
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def log(*a):
    print(time.strftime("[%H:%M:%S]"), *a, flush=True)


def sh(cmd):
    r = subprocess.run(cmd, shell=True, executable="/bin/bash", capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"cmd failed rc={r.returncode}: {cmd}\n{r.stderr[-2000:]}")
    return r


def parser_path():
    hits = glob.glob(os.path.join(IN, "**", "gnomad_vcf_parse.py"), recursive=True)
    if not hits:
        raise SystemExit("gnomad_vcf_parse.py not in IN_DIR")
    return hits[0]


def build_regions(workdir):
    """MANE Select CDS + stop codon exons, padded 10 bp, merged per chromosome (BED, 0-based)."""
    gtf = os.path.join(workdir, "mane.gtf.gz")
    sh(f"curl -sSfL --retry 5 -o {gtf} {MANE_GTF}")
    import gzip
    iv = {}
    with gzip.open(gtf, "rt") as fh:
        for ln in fh:
            if ln[0] == "#":
                continue
            f = ln.split("\t")
            if f[2] not in ("CDS", "stop_codon"):
                continue
            c = f[0] if f[0].startswith("chr") else "chr" + f[0]
            iv.setdefault(c, []).append((max(0, int(f[3]) - 1 - 10), int(f[4]) + 10))
    paths = {}
    tot = 0
    for c, lst in iv.items():
        lst.sort()
        m = []
        for s, e in lst:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        p = os.path.join(workdir, f"{c}.bed")
        with open(p, "w") as o:
            for s, e in m:
                o.write(f"{c}\t{s}\t{e}\n")
                tot += e - s
        paths[c] = p
    log(f"MANE coding regions: {sum(1 for _ in paths)} chromosomes, {tot/1e6:.1f} Mb")
    return paths


def run_chrom(mode, chrom, parse, regions, odir):
    url = f"{BASE}/{mode}/gnomad.{mode}.v4.1.sites.{chrom}.vcf.bgz"
    tsv = os.path.join(odir, f"{chrom}.tsv")
    t0 = time.time()
    if mode == "exomes":
        cmd = (f"set -o pipefail; curl -sSfL --retry 5 {url} | gzip -dc | "
               f"python3 {parse} {tsv} 2> {tsv}.err")
    else:
        if chrom not in regions:
            return chrom, 0, 0.0
        wd = os.path.join(odir, f"_tbx_{chrom}")
        os.makedirs(wd, exist_ok=True)
        cmd = (f"set -o pipefail; cd {wd} && /opt/hts/bin/tabix -h -R {regions[chrom]} {url} | "
               f"python3 {parse} {tsv} 2> {tsv}.err")
    sh(cmd)
    sh(f"gzip -f {tsv}")
    err = open(f"{tsv}.err").read().strip()
    log(f"{mode} {chrom}: {err}  ({time.time()-t0:.0f}s)")
    return chrom, os.path.getsize(tsv + ".gz"), time.time() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=["exomes", "genomes"])
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--chroms", default="")
    a = ap.parse_args()
    parse = parser_path()
    odir = os.path.join(OUT, a.mode)
    os.makedirs(odir, exist_ok=True)
    regions = {}
    if a.mode == "genomes":
        # Colab's stock tabix lacks libcurl ("Protocol not supported"); install htslib from bioconda
        if not os.path.exists("/opt/hts/bin/tabix"):
            sh("mkdir -p /opt/mm && curl -sSfL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C /opt/mm bin/micromamba")
            sh("/opt/mm/bin/micromamba create -y -q -p /opt/hts -c conda-forge -c bioconda htslib")
        sh("/opt/hts/bin/tabix --version | head -1")
        regions = build_regions(odir)
    chroms = a.chroms.split(",") if a.chroms else CHROMS
    # biggest first
    order = ["chr1", "chr2", "chr19", "chr17", "chr11", "chr3", "chr6", "chr12", "chr7", "chr5", "chr9", "chr16",
             "chr4", "chr10", "chr8", "chr14", "chr15", "chrX", "chr20", "chr1", "chr13", "chr22", "chr18", "chr21", "chrY"]
    chroms = sorted(set(chroms), key=lambda c: order.index(c) if c in order else 99)
    done, fails = {}, {}
    t0 = time.time()
    with ThreadPoolExecutor(a.workers) as ex:
        futs = {ex.submit(run_chrom, a.mode, c, parse, regions, odir): c for c in chroms}
        for fu in as_completed(futs):
            c = futs[fu]
            try:
                done[c] = fu.result()[1:]
            except Exception as e:
                fails[c] = str(e)[-800:]
                log(f"FAILED {c}: {fails[c]}")
    # retry failures once, serially
    for c in list(fails):
        try:
            done[c] = run_chrom(a.mode, c, parse, regions, odir)[1:]
            fails.pop(c)
        except Exception as e:
            fails[c] = str(e)[-800:]
    log(f"scan finished in {time.time()-t0:.0f}s; ok {len(done)}, failed {len(fails)}")
    import pandas as pd
    frames = []
    for c in chroms:
        p = os.path.join(odir, f"{c}.tsv.gz")
        if os.path.exists(p):
            frames.append(pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False))
    df = pd.concat(frames, ignore_index=True)
    df = df.drop_duplicates(["chrom", "pos", "ref", "alt"])
    df.to_parquet(os.path.join(OUT, f"{a.mode}_variants.parquet"), index=False)
    summ = {"mode": a.mode, "rows": int(len(df)), "by_cls": df["cls"].value_counts().to_dict(),
            "chroms_ok": sorted(done), "chroms_failed": fails, "elapsed_s": round(time.time() - t0)}
    json.dump(summ, open(os.path.join(OUT, f"{a.mode}_scan_log.json"), "w"), indent=1)
    log(json.dumps(summ)[:1500])
    if fails:
        sys.exit(2)


if __name__ == "__main__":
    main()
