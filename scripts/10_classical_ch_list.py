"""74 classical clonal-haematopoiesis genes (Bernstein et al. 2024 Nat Genet, Supplementary Table 3), used as positive controls.
Usage: python 10_classical_ch_list.py <Bernstein 2024 Supplementary Tables xlsx>"""
import sys
import pandas as pd
from rdata.proj import Project
P = Project(__file__)
ALIAS = {"MLL": "KMT2A", "MLL2": "KMT2D", "MLL3": "KMT2C"}
with P.run(__file__) as run:
    run.input("bernstein2024_supp_tables", path=sys.argv[1], url="https://doi.org/10.1038/s41588-024-01755-1")
    g = sorted(set(ALIAS.get(x, x) for x in pd.read_excel(sys.argv[1], "Table S3").iloc[:, 0].astype(str)))
    run.table("classical_ch_genes", pd.DataFrame({"gene": g}), note="74 classical CH genes (Bernstein 2024 Supp Table 3; MLL->KMT2A, MLL2->KMT2D)")
    print(len(g))
