"""Table S1 of the manuscript (Excel, one sheet per question), read from the project database.

Sheets: (1) calibrated exome test for every gene with >= 5 truncating singletons; (2) the 45 genes at q < 0.05 with the per-gene
depth control, support outside allele balance and whether the gene is shown in the figures; (3) clonal share of the 28 genes;
(4) the 45 genes in carriers outside and inside UK Biobank; (5) class enrichment; (6) genome counts for the
nonestablished genes with genome truncating singletons.
"""
from pathlib import Path

import duckdb
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'manuscript' / 'supplement' / 'Table_S1.xlsx'
OUT.parent.mkdir(parents=True, exist_ok=True)
con = duckdb.connect(str(ROOT / 'db' / 'tether.duckdb'), read_only=True)
q = lambda s: con.execute(s).df()

A = q("""select gene, loeuf_decile + 1 as loeuf_decile, n_plof, k_plof, n_syn, k_syn, p0, selection_or, p_sel, q_sel, classical_ch
         from exomes_calibrated_gene_tests where n_plof >= 5 order by p_sel""")
A.columns = ['Gene', 'gnomAD LOEUF decile (1 = most constrained)', 'Truncating singletons', 'Truncating singletons below 0.35',
             'Synonymous singletons', 'Synonymous singletons below 0.35', 'Expected proportion below 0.35 (calibrated, p0)',
             'Selection odds ratio', 'p (one-sided binomial)', 'q (Benjamini–Hochberg)', 'Established clonal hematopoiesis gene']

D = q("""select gene, n_plof, k_plof, selection_or, q_sel, classical_ch, n_plof_dp30, k_plof_dp30, n_syn_dp30, k_syn_dp30,
                selection_or_dp30, p_sel_dp30, depth_robust, genome_support, msk_support, main_figure
         from exomes_depth_robust order by main_figure desc, q_sel""")
D.columns = ['Gene', 'Truncating singletons', 'Below 0.35', 'Selection odds ratio', 'q', 'Established clonal hematopoiesis gene',
             'Truncating singletons, depth ≥ 30', 'Below 0.35, depth ≥ 30', 'Synonymous singletons, depth ≥ 30',
             'Synonymous below 0.35, depth ≥ 30', 'Selection odds ratio, depth ≥ 30', 'p, depth ≥ 30', 'Depth-robust',
             'Genome support (p < 0.05)', 'Paired blood–tumor support (q < 0.05)', 'Shown in the figures']

C = q("""select gene, n_plof, k_plof, p0, clonal_share, clonal_lo, clonal_hi from exomes_clonal_share order by clonal_share desc""")
C.columns = ['Gene', 'Truncating singletons', 'Below 0.35', 'Expected proportion below 0.35 (calibrated, p0)', 'Somatic fraction (lower bound)',
             'Somatic fraction, lower 95%', 'Somatic fraction, upper 95%']

U = q("""select u.gene, u.subset, u.n_plof, u.k_plof, u.selection_or, u.p_sel, d.main_figure from exomes_nonukb_genes u
         join exomes_depth_robust d using (gene) order by d.main_figure desc, u.gene, u.subset""")
U['subset'] = U.subset.map({'non_ukb': 'outside UK Biobank', 'ukb': 'inside UK Biobank'}).fillna(U.subset)
U.columns = ['Gene', 'Carriers', 'Truncating singletons', 'Below 0.35', 'Selection odds ratio', 'p', 'Shown in the figures']

G = q("""select gene, size_plof, sum_plof, size_syn, sum_syn, syn_share_shrunk from genomes_replication_per_gene
         order by sum_plof desc, gene""")
G.columns = ['Gene', 'Truncating singletons', 'Truncating singletons below 0.35', 'Synonymous singletons',
             'Synonymous singletons below 0.35', 'Expected proportion below 0.35 (calibrated, p0)']

K = q("select class_def, outcome, class_genes, selected_in_class, null_median, null_q95, p_empirical, logit_or, logit_lo, logit_hi, logit_p, selected_genes from class_enrichment_matched")
K['outcome'] = K.outcome.map({'sel_main': 'in the 28 genes', 'sel_q': 'q < 0.05 at all depths'})
K['class_def'] = K.class_def.map({'A or B': 'dominant-disorder or chromatin-complex', 'A': 'dominant-disorder (ClinGen)', 'B': 'chromatin-complex subunit', 'A and B': 'both'})
K.columns = ['Class', 'Outcome', 'Class genes tested', 'Selected in class', 'Matched sets, median', 'Matched sets, 95th percentile',
             'Empirical p', 'Logistic odds ratio', 'Lower 95%', 'Upper 95%', 'Logistic p', 'Selected genes']

H = q("select gene_name, set, n_syn, n_mis, n_non, n_spl, obs_t, exp_t, wnon_cv, ptrunc_cv, q_new21 from colony_pergene_truncating")
H.columns = ['Gene', 'Set', 'Synonymous', 'Missense', 'Nonsense', 'Essential splice', 'Truncating observed', 'Truncating expected (neutral)',
             'Truncating dN/dS', 'p (one-sided)', 'q (over the 21 new genes)']
HS = q("select set, genes, obs_truncating, exp_truncating, obs_exp, p_poisson, null_median, p_emp from colony_geneset_truncating")
HS.columns = ['Gene set', 'Genes', 'Truncating observed', 'Truncating expected', 'Observed/expected', 'Poisson p', 'Matched sets, median', 'Empirical p']

with pd.ExcelWriter(OUT) as w:
    pd.DataFrame({'Table S1': [
        'Sheet 1: calibrated exome test (gnomAD v4.1, autosomal singletons outside segmental duplications) for every gene with at least five truncating singletons.',
        'Sheet 2: the 45 genes at q < 0.05, with the per-gene depth control (carriers with at least 30 reads) and support outside allele balance; genes shown in the figures are depth-robust or supported.',
        'Sheet 3: somatic fraction of truncating singletons, (p - p0)/(1 - p0), with the Wilson 95% interval of p (p0 treated as fixed), for the 28 selected genes; a lower bound, because gnomAD omits heterozygous genotypes below allele balance 0.2.',
        'Sheet 4: the 45 genes in carriers outside and inside UK Biobank, each subset calibrated separately.',
        'Sheet 5: developmental-disorder and chromatin-complex genes among the selected genes, against 2,000 gene sets matched for LOEUF decile and number of truncating singletons (established clonal hematopoiesis genes excluded).',
        'Sheet 6: gnomAD v4.1 genomes, singleton counts for the 32 of the 38 nonestablished exome genes that carry at least one truncating singleton in genomes.',
        'Sheet 7: truncating substitutions in genomes of single-HSC-derived colonies (Mitchell et al. 2022; dNdScv reanalysis of the published coding mutations): gene sets against 10,000 random sets matched for expected count (top), and the 28 retained genes (below).']}).to_excel(w, sheet_name='About', index=False)
    A.to_excel(w, sheet_name='All genes', index=False); D.to_excel(w, sheet_name='45 genes', index=False)
    C.to_excel(w, sheet_name='Somatic fraction', index=False); U.to_excel(w, sheet_name='UK Biobank split', index=False)
    K.to_excel(w, sheet_name='Class enrichment', index=False); G.to_excel(w, sheet_name='Genomes', index=False)
    HS.to_excel(w, sheet_name='HSC colonies', index=False); H.to_excel(w, sheet_name='HSC colonies', index=False, startrow=len(HS) + 3)
print(OUT, len(A), len(D), len(C), len(U), len(G))
