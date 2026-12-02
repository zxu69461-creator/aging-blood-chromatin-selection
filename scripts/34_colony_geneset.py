"""CHARTER 6.10 (additional analysis, specified 2026-12-01): truncating selection of the retained genes in single-HSC-derived
colony genomes (Mitchell et al. 2022), from the dNdScv rerun of 33_colony_dndscv.R.

Per gene, the neutral expectation of truncating substitutions (nonsense + essential splice) is (exp_non + exp_spl) scaled by the
gene's covariate-model rate (exp_syn_cv / exp_syn). Set statistic: observed / expected truncating substitutions summed over the
set; one-sided Poisson P; empirical P against 10,000 random sets of the same size drawn from genes outside the retained set and
the 74 established CH genes, matched gene for gene on the decile of expected truncating substitutions. Per-gene: dNdScv
ptrunc_cv with Benjamini-Hochberg over the 21 new genes.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import poisson
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
from rdata.proj import Project  # noqa: E402

P = Project(__file__)


def rt(name):
    with P.connect() as con:
        return con.execute(f'select * from "{name}"').df()

W = ROOT / 'work' / 'colony'
rng = np.random.default_rng(20261201)

with P.run(__file__, params={'n_null': 10000, 'seed': 20261201, 'match': 'expected-truncation decile'}) as run:
    run.input('mitchell2022:dnds_annotmuts_all.csv', path=str(ROOT / 'raw' / 'mitchell2022' / 'dnds_annotmuts_all.csv'))
    gm = pd.read_csv(W / 'genemuts.tsv', sep='\t')
    sel = pd.read_csv(W / 'sel_cv.tsv', sep='\t')
    gm['obs_t'] = gm.n_non + gm.n_spl
    gm['exp_t'] = (gm.exp_non + gm.exp_spl) * gm.exp_syn_cv / gm.exp_syn
    run.input('table:exomes_depth_robust'); run.input('table:classical_ch_genes')
    ret = rt('exomes_depth_robust'); ret = ret[ret.main_figure][['gene', 'classical_ch']]
    est74 = set(rt('classical_ch_genes').gene)
    new = ret[~ret.classical_ch].gene.tolist(); est7 = ret[ret.classical_ch].gene.tolist()
    panel4 = ['MGA', 'ARID1A', 'KMT2C', 'ARID2']
    pool = gm[~gm.gene_name.isin(set(ret.gene) | est74) & (gm.exp_t > 0)].copy()
    pool['dec'] = pd.qcut(pool.exp_t, 10, labels=False, duplicates='drop')
    edges = pd.qcut(pool.exp_t, 10, retbins=True, duplicates='drop')[1]

    def set_stat(genes):
        x = gm[gm.gene_name.isin(genes)]
        return int(x.obs_t.sum()), float(x.exp_t.sum())

    def null_ratio(genes):
        x = gm[gm.gene_name.isin(genes)]
        d = np.clip(np.searchsorted(edges, x.exp_t.values, side='right') - 1, 0, len(edges) - 2)
        by = {k: v.index.values for k, v in pool.groupby('dec')}
        out = np.empty(10000)
        for i in range(10000):
            idx = [rng.choice(by[k]) for k in d]
            s = pool.loc[idx]
            out[i] = s.obs_t.sum() / s.exp_t.sum()
        return out

    rows = []
    for label, genes in [('new21', new), ('panel4', panel4), ('established7', est7), ('retained28', ret.gene.tolist())]:
        o, e = set_stat(genes)
        nr = null_ratio(genes)
        ratio = o / e
        rows.append({'set': label, 'genes': len(genes), 'obs_truncating': o, 'exp_truncating': round(e, 3), 'obs_exp': ratio,
                     'p_poisson': float(poisson.sf(o - 1, e)), 'null_median': float(np.median(nr)),
                     'p_emp': float((np.sum(nr >= ratio) + 1) / (len(nr) + 1))})
    res = pd.DataFrame(rows)
    print(res.round(4).to_string(index=False))
    run.table('colony_geneset_truncating', res, note='Mitchell 2022 colony genomes: truncating obs/exp for gene sets vs matched random sets (CHARTER 6.10)')

    pg = sel[sel.gene_name.isin(new + est7)][['gene_name', 'n_syn', 'n_mis', 'n_non', 'n_spl', 'wmis_cv', 'wnon_cv', 'ptrunc_cv']].copy()
    pg = pg.merge(gm[['gene_name', 'obs_t', 'exp_t']], on='gene_name')
    m = pg.gene_name.isin(new)
    pg.loc[m, 'q_new21'] = multipletests(pg.loc[m, 'ptrunc_cv'], method='fdr_bh')[1]
    pg['set'] = np.where(m, 'new', 'established')
    pg = pg.sort_values(['set', 'ptrunc_cv'])
    print(pg.round(4).to_string(index=False))
    run.table('colony_pergene_truncating', pg, note='Mitchell 2022 colony genomes: per-gene dNdScv for the retained genes; q_new21 = BH over the 21 new genes')

    # sensitivity (CHARTER 6.10 note, 2026-12-01): dNdScv default cap of three mutations per gene per donor
    g3 = pd.read_csv(W / 'genemuts_cap3.tsv', sep='\t'); s3 = pd.read_csv(W / 'sel_cv_cap3.tsv', sep='\t').set_index('gene_name')
    g3['obs_t'] = g3.n_non + g3.n_spl; g3['exp_t'] = (g3.exp_non + g3.exp_spl) * g3.exp_syn_cv / g3.exp_syn
    x3 = g3[g3.gene_name.isin(new)]
    q3 = pd.Series(multipletests(s3.loc[new, 'ptrunc_cv'], method='fdr_bh')[1], index=new)
    cap = pd.DataFrame([{'analysis': 'cap 3 per gene per donor', 'obs_new21': int(x3.obs_t.sum()), 'exp_new21': float(x3.exp_t.sum()),
                         'obs_exp_new21': float(x3.obs_t.sum() / x3.exp_t.sum()),
                         'p_poisson_new21': float(poisson.sf(int(x3.obs_t.sum()) - 1, float(x3.exp_t.sum()))),
                         **{f'{g}_obs': int(g3.set_index('gene_name').obs_t[g]) for g in ['ZNF318', 'ARID2', 'SRCAP']},
                         **{f'{g}_q': float(q3[g]) for g in ['ZNF318', 'ARID2', 'SRCAP']}}])
    print(cap.round(4).to_string(index=False))
    run.table('colony_cap3_sensitivity', cap, note='Mitchell 2022 colony genomes: dNdScv default cap of 3 mutations per gene per donor')
