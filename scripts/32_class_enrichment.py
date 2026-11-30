"""CHARTER §6.9 (specified 2026-11-30, commit 76972af, before any output): are developmental-disorder and chromatin-complex genes
over-represented among the genes selected in blood, compared with genes of equal detection power?

Universe: genes with >= 5 truncating singletons in the exome scan, not among the 74 established CH genes.
Class A: ClinGen gene-disease validity, autosomal dominant, Definitive or Strong (2026-11 release).
Class B: the 370 chromatin-complex subunits of table chromatin_complex_subunits (built 2026-11-28).
Primary class A or B; secondary A, B, A and B. Outcome: new gene in the final 28 (primary); q < 0.05 at all depths (secondary).
Null: 2,000 control sets, each class gene replaced by a random non-class gene of the same LOEUF decile and truncating-singleton bin.
Sensitivity: logistic regression outcome ~ class + LOEUF decile (categorical) + log(truncating singletons).
"""
import sys

import numpy as np
import pandas as pd

from rdata.proj import Project  # noqa: E402

P = Project(__file__)
CLINGEN = 'data/Clingen_Gene_Disease_202611/Clingen-Gene-Disease-Summary.csv'
BINS = [5, 8, 12, 20, 40, 80, np.inf]
N_NULL, SEED = 2000, 20261130


def rt(name):
    with P.connect() as con:
        return con.execute(f'select * from "{name}"').df()


with P.run(__file__, params={'universe': 'n_plof >= 5, not classical', 'class_A': 'ClinGen AD Definitive/Strong', 'class_B': 'chromatin_complex_subunits',
                             'match': 'LOEUF decile x truncating-singleton bin ' + str(BINS[:-1]), 'n_null': N_NULL, 'seed': SEED}) as run:
    run.input('table:exomes_calibrated_gene_tests'); run.input('table:exomes_depth_robust'); run.input('table:chromatin_complex_subunits')
    run.input('clingen_gene_disease_202611', path=CLINGEN)
    T = rt('exomes_calibrated_gene_tests')
    T = T[(T.n_plof >= 5) & ~T.classical_ch.astype(bool)].copy()
    main = set(rt('exomes_depth_robust').query('main_figure').gene)
    cg = pd.read_csv(CLINGEN, skiprows=4, header=0, dtype=str).iloc[1:]
    cg.columns = ['gene', 'hgnc', 'disease', 'mondo', 'moi', 'sop', 'cls', 'url', 'date', 'gcep']
    A = set(cg[(cg.moi == 'AD') & cg.cls.isin(['Definitive', 'Strong'])].gene)
    B = set(rt('chromatin_complex_subunits').gene)
    T['A'] = T.gene.isin(A); T['B'] = T.gene.isin(B)
    T['sel_main'] = T.gene.isin(main); T['sel_q'] = T.q_sel < 0.05
    T['dec'] = T.loeuf_decile.fillna(-1).astype(int)
    T['nbin'] = pd.cut(T.n_plof, BINS, right=False, labels=False)
    T['stratum'] = T.dec.astype(str) + '_' + T.nbin.astype(str)
    rng = np.random.default_rng(SEED)
    rows = []
    for cname, mask in [('A or B', T.A | T.B), ('A', T.A), ('B', T.B), ('A and B', T.A & T.B)]:
        cls, non = T[mask], T[~mask]
        pools = {s: g for s, g in non.groupby('stratum')}
        strata = cls.stratum.values
        ok = np.array([s in pools for s in strata])
        for outcome in ('sel_main', 'sel_q'):
            obs = int(cls[outcome][ok].sum())
            null = np.zeros(N_NULL, int)
            for i in range(N_NULL):
                null[i] = sum(int(pools[s][outcome].values[rng.integers(len(pools[s]))]) for s in strata[ok])
            p_emp = (1 + (null >= obs).sum()) / (1 + N_NULL)
            # sensitivity: logistic regression
            import statsmodels.formula.api as smf
            d = T.assign(cls=mask.astype(int), y=T[outcome].astype(int), lognp=np.log(T.n_plof))
            try:
                m = smf.logit('y ~ cls + C(dec) + lognp', data=d).fit(disp=0, method='bfgs', maxiter=500)
                lr_or, lr_lo, lr_hi, lr_p = np.exp(m.params['cls']), *np.exp(m.conf_int().loc['cls']), m.pvalues['cls']
            except Exception:
                lr_or = lr_lo = lr_hi = lr_p = np.nan
            rows.append(dict(class_def=cname, outcome=outcome, class_genes=int(mask.sum()), matched=int(ok.sum()),
                             selected_in_class=obs, null_median=float(np.median(null)), null_q95=float(np.quantile(null, 0.95)),
                             ratio_to_null=obs / max(np.median(null), 0.5), p_empirical=p_emp, logit_or=lr_or, logit_lo=lr_lo, logit_hi=lr_hi, logit_p=lr_p,
                             selected_genes=','.join(sorted(cls.gene[cls[outcome]]))))
    R = pd.DataFrame(rows)
    run.table('class_enrichment_matched', R, note='CHARTER §6.9: selected new genes among ClinGen AD definitive/strong and chromatin-complex genes vs LOEUF-decile x truncating-singleton-bin matched genes; 2,000 draws; logistic sensitivity')
    pd.set_option('display.width', 250)
    print(R.drop(columns=['selected_genes']).round(4).to_string(index=False))
    print(R[['class_def', 'outcome', 'selected_genes']].to_string(index=False))
