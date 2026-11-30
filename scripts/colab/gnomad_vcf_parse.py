"""Independent gnomAD v4.1 sites-VCF parser for the tether project (written 2026-11-28, not derived from legacy code).

Reads VCF text on stdin (header included), keeps PASS variants whose MANE Select consequence is synonymous,
missense or predicted loss of function (LOFTEE HC/LC on stop_gained, frameshift, essential splice), and writes
one TSV row per variant with the allele-balance, age and depth histograms gnomAD publishes for heterozygous
carriers.

Usage:  <vcf text> | python3 gnomad_vcf_parse.py OUT.tsv [--max-ac-syn 2000] [--max-ac-mis 20]
"""
import sys

PLOF_CSQ = {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant"}
OUT_COLS = ["chrom", "pos", "ref", "alt", "gene", "transcript", "cls", "csq", "lof", "lof_filter", "lof_flags",
            "hgvsp", "protein_pos", "cds_pos", "exon", "ac", "an", "nhomalt",
            "ab_hist", "age_het_lt30", "age_hist_het", "age_het_gt80", "dp_hist_alt", "dp_alt_gt100", "ac_non_ukb"]
KEYS = ["AC", "AN", "nhomalt", "ab_hist_alt_bin_freq", "age_hist_het_bin_freq", "age_hist_het_n_smaller",
        "age_hist_het_n_larger", "dp_hist_alt_bin_freq", "dp_hist_alt_n_larger", "AC_non_ukb"]


def get(info, key):
    """info starts with ';' so ';KEY=' matches whole keys only."""
    p = info.find(";" + key + "=")
    if p < 0:
        return ""
    s = p + len(key) + 2
    e = info.find(";", s)
    return info[s:] if e < 0 else info[s:e]


def main():
    out_path = sys.argv[1]
    max_ac_syn, max_ac_mis = 2000, 20
    a = sys.argv[2:]
    for i, x in enumerate(a):
        if x == "--max-ac-syn":
            max_ac_syn = int(a[i + 1])
        if x == "--max-ac-mis":
            max_ac_mis = int(a[i + 1])
    fmt, ix = None, {}
    n_in = n_pass = n_out = 0
    out = open(out_path, "w")
    out.write("\t".join(OUT_COLS) + "\n")
    for line in sys.stdin:
        if line[0] == "#":
            if line.startswith("##INFO=<ID=vep,"):
                fmt = line.split("Format: ")[1].split('"')[0].strip().split("|")
                ix = {k: j for j, k in enumerate(fmt)}
            continue
        if fmt is None:
            raise SystemExit("vep header not found")
        n_in += 1
        f = line.rstrip("\n").split("\t", 8)
        if f[6] != "PASS":
            continue
        n_pass += 1
        info = ";" + f[7]
        p = info.find(";vep=")
        if p < 0:
            continue
        vep = info[p + 5:].split(";", 1)[0]
        if ("synonymous_variant" not in vep and "missense_variant" not in vep
                and "|HC|" not in vep and "|LC|" not in vep):
            continue
        ac_s = get(info, "AC")
        if not ac_s:
            continue
        ac = int(ac_s)
        if ac < 1:
            continue
        ref, alt = f[3], f[4]
        is_snv = len(ref) == 1 and len(alt) == 1
        best = None
        for tr in vep.split(","):
            t = tr.split("|")
            if len(t) < len(fmt) or not t[ix["MANE_SELECT"]] or t[ix["BIOTYPE"]] != "protein_coding":
                continue
            csqs = t[ix["Consequence"]].split("&")
            lof = t[ix["LoF"]]
            if lof in ("HC", "LC") and (PLOF_CSQ & set(csqs)):
                cls = "plof"
            elif "missense_variant" in csqs and is_snv:
                cls = "mis"
            elif csqs == ["synonymous_variant"] and is_snv:
                cls = "syn"
            else:
                continue
            best = (t, cls, csqs, lof)
            break
        if best is None:
            continue
        t, cls, csqs, lof = best
        if (cls == "syn" and ac > max_ac_syn) or (cls == "mis" and ac > max_ac_mis):
            continue
        v = [get(info, k) for k in KEYS]
        row = [f[0], f[1], ref, alt, t[ix["SYMBOL"]], t[ix["Feature"]], cls, "&".join(csqs), lof,
               t[ix["LoF_filter"]], t[ix["LoF_flags"]], t[ix["HGVSp"]], t[ix["Protein_position"]],
               t[ix["CDS_position"]], t[ix["EXON"]], str(ac), v[1], v[2],
               v[3], v[5] or "0", v[4], v[6] or "0", v[7], v[8] or "0", v[9]]
        out.write("\t".join(row) + "\n")
        n_out += 1
    out.close()
    print(f"lines {n_in:,}  PASS {n_pass:,}  rows {n_out:,} -> {out_path}", file=sys.stderr)
    if n_in > 0 and n_out == 0:
        raise SystemExit("zero rows written from non-empty input")


if __name__ == "__main__":
    main()
