"""Ingest the MSK-CH 2023 dndscv results (scripts/21_msk_dndscv.R) into the project database.

Usage: python 22_ingest_msk_dndscv.py <dndscv output dir>
"""
import sys
from pathlib import Path
import pandas as pd
from statsmodels.stats.multitest import multipletests
from rdata.proj import Project

P = Project(__file__)
D = Path(sys.argv[1])
with P.run(__file__, params={"blood_vaf_min": 0.02, "blood_to_tumour_min": 3, "max_muts_per_gene_per_sample": 3}) as run:
    run.input("msk_ch_2023:data_mutations.txt", path=str(P.root / "raw/msk_ch_2023/data_mutations.txt"),
              url="https://github.com/cBioPortal/datahub/tree/master/public/msk_ch_2023")
    run.input("script:21_msk_dndscv.R", path=str(P.root / "scripts/21_msk_dndscv.R"))
    run.input("dndscv_versions", path=str(D / "versions.txt"), note=open(D / "versions.txt").read().strip().replace("\n", "; "))
    for tag in ["bloodspecific", "allcalls"]:
        s = pd.read_csv(D / f"sel_cv_{tag}.tsv", sep="\t")
        s["qtrunc_bh"] = multipletests(s.ptrunc_cv, method="fdr_bh")[1]
        s["qmis_bh"] = multipletests(s.pmis_cv, method="fdr_bh")[1]
        s["qind_bh"] = multipletests(s.pind_cv, method="fdr_bh")[1]
        run.table(f"msk_ch_dndscv_{tag}", s,
                  note=f"MSK-CH 2023 blood CH calls ({tag}; one record per patient-variant), dndscv per-gene dN/dS on IMPACT panel genes (GRCh37); qtrunc_bh = BH over ptrunc_cv")
        g = pd.read_csv(D / f"global_{tag}.tsv", sep="\t")
        run.table(f"msk_ch_dndscv_global_{tag}", g, note=f"MSK-CH 2023 ({tag}): global dN/dS by mutation class with 95% CI")
    print("ingested")
