"""Which subunits of chromatin complexes are selected in aging blood? Subunit lists from EBI Complex Portal (human,
complexes annotated with chromatin / histone GO terms); selection from the calibrated gnomAD singleton test and
MSK-CH dN/dS; essentiality from DepMap 26Q1 Chronos (mean effect across all lines, and in myeloid lines).

Sharedness = fraction of a family's complex variants that contain the subunit (1 = shared core, low = variant-defining).
"""
import sys
import re
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact
from rdata.proj import Project

P = Project(__file__)


def rt(name):
    with P.connect() as con:
        return con.execute(f'select * from "{name}"').df()


CPX = P.root / "raw/complexportal/9606.tsv"
HGNC = "data/hgnc_complete_set.txt"
CHRONOS = "data/depmap_26q1_chronos_gene_effect/gene_effect_26q1_chronos.csv"
MODEL = "data/depmap_24q4_public/Model.csv"
GO_RE = re.compile(r"chromatin|histone|heterochromatin|nucleosome|polycomb", re.I)

with P.run(__file__, params={"go_regex": GO_RE.pattern, "min_plof_singletons": 5, "selected": "q_sel < 0.05"}) as run:
    for k, pth, url in [("complexportal_9606", CPX, "https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/9606.tsv"),
                        ("hgnc_complete_set", HGNC, "https://www.genenames.org"),
                        ("depmap_26q1_chronos", CHRONOS, "https://depmap.org/portal/data_page/"),
                        ("depmap_24q4_model", MODEL, "https://depmap.org/portal/data_page/")]:
        run.input(k, path=str(pth), url=url)
    cp = pd.read_csv(CPX, sep="\t", dtype=str)
    cp = cp[cp["Go Annotations"].fillna("").str.contains(GO_RE)]
    h = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "uniprot_ids", "locus_type"])
    u2s = {}
    for sym, ids in zip(h.symbol, h.uniprot_ids.fillna("")):
        for i in ids.split("|"):
            if i:
                u2s[i] = sym
    rows = []
    for _, r in cp.iterrows():
        fam = re.split(r",| variant", r["Recommended name"])[0].strip()
        parts = r["Expanded participant list"] if isinstance(r["Expanded participant list"], str) else r["Identifiers (and stoichiometry) of molecules in complex"]
        for p in str(parts).split("|"):
            acc = p.split("(")[0].split("-")[0]
            if acc in u2s:
                rows.append((r["#Complex ac"], r["Recommended name"], fam, u2s[acc]))
    sub = pd.DataFrame(rows, columns=["complex_ac", "complex_name", "family", "gene"]).drop_duplicates()
    nfam = sub.groupby("family").complex_ac.nunique()
    share = sub.groupby(["family", "gene"]).complex_ac.nunique().reset_index(name="n_in")
    share["sharedness"] = share.n_in / share.family.map(nfam)
    gene_share = share.groupby("gene").agg(families=("family", lambda x: "; ".join(sorted(set(x)))),
                                           max_sharedness=("sharedness", "max"), min_sharedness=("sharedness", "min")).reset_index()
    # DepMap essentiality
    ch = pd.read_csv(CHRONOS, index_col=0)
    ch.columns = [c.split(" (")[0] for c in ch.columns]
    model = pd.read_csv(MODEL, usecols=["ModelID", "OncotreeLineage"])
    myeloid = set(model[model.OncotreeLineage == "Myeloid"].ModelID)
    is_my = ch.index.isin(myeloid)
    ess = pd.DataFrame({"gene": ch.columns, "chronos_mean": ch.mean().values,
                        "frac_lines_lt_m05": (ch < -0.5).mean().values,
                        "chronos_myeloid": ch[is_my].mean().values, "chronos_other": ch[~is_my].mean().values})
    print("DepMap lines:", ch.shape[0], "myeloid:", int(is_my.sum()))
    cal = rt("exomes_calibrated_gene_tests")[["gene", "n_plof", "k_plof", "selection_or", "p_sel", "q_sel", "classical_ch"]]
    msk = rt("msk_ch_dndscv_bloodspecific")[["gene_name", "wnon_cv", "wind_cv", "ptrunc_cv", "qtrunc_bh"]].rename(columns={"gene_name": "gene"})
    d = gene_share.merge(cal, on="gene", how="left").merge(msk, on="gene", how="left").merge(ess, on="gene", how="left")
    d["selected_gnomad"] = d.q_sel < 0.05
    d["selected_msk"] = d.qtrunc_bh < 0.1
    run.table("chromatin_complex_subunits", d, note="Complex Portal chromatin-complex subunits with gnomAD calibrated selection, MSK-CH dN/dS and DepMap 26Q1 Chronos essentiality")
    run.table("chromatin_complex_membership", sub, note="Complex Portal (human) chromatin complexes: complex, family (name before variant suffix), subunit gene")
    t = d[d.n_plof >= 5]
    a = t[t.selected_gnomad]; b = t[~t.selected_gnomad]
    mw = mannwhitneyu(a.chronos_mean.dropna(), b.chronos_mean.dropna(), alternative="greater")
    ess_sel = int((a.frac_lines_lt_m05 > 0.5).sum()); ess_non = int((b.frac_lines_lt_m05 > 0.5).sum())
    fe = fisher_exact([[ess_sel, len(a) - ess_sel], [ess_non, len(b) - ess_non]])
    mw2 = mannwhitneyu(a.max_sharedness, b.max_sharedness, alternative="less")
    summ = pd.DataFrame([{"subunits_total": len(d), "subunits_testable": len(t), "selected": len(a),
                          "chronos_mean_selected_median": a.chronos_mean.median(), "chronos_mean_unselected_median": b.chronos_mean.median(),
                          "mw_p_less_essential": mw.pvalue, "common_essential_selected": ess_sel, "common_essential_unselected": ess_non,
                          "fisher_or_essential": fe[0], "fisher_p": fe[1],
                          "sharedness_selected_median": a.max_sharedness.median(), "sharedness_unselected_median": b.max_sharedness.median(),
                          "mw_p_less_shared": mw2.pvalue}])
    run.table("chromatin_complex_summary", summ, note="selected vs unselected chromatin-complex subunits: DepMap essentiality and sharedness")
    print(summ.T.to_string())
    print(a.sort_values("p_sel")[["gene", "families", "max_sharedness", "n_plof", "selection_or", "q_sel", "qtrunc_bh", "chronos_mean", "frac_lines_lt_m05"]].to_string(index=False))
    print("essential, testable, not selected:", ", ".join(b[b.frac_lines_lt_m05 > 0.5].sort_values("chronos_mean").gene.head(40)))
