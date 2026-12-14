#!/usr/bin/env python
# Code release header: sums raw counts into pseudobulks for the CNV score (Methods: Copy-number inference).
# Luminal part: one pseudobulk per luminal cluster (cluster_id; 815), the summed raw counts of all its cells.
# Non-luminal part: one pseudobulk per sample (library_id) and atlas cell type (17 non-luminal types), every non-empty pair.
# cnv_reference marks the luminal clusters without an ETS call in normal and benign samples. 03_pseudobulk_cnv_pipeline.R does not use batch_group.
# Input: the deposited all_cells_metadata.csv and all_cells_integrated.h5ad (X = raw counts), and genes.gtf of the 10x Genomics
# reference GRCh38-2020-A (md5 checked). Output (in <out>): counts.mtx (genes x pseudobulks), pseudobulks.csv, genes.csv.
"""Usage: python 01_pseudobulks.py all_cells_metadata.csv all_cells_integrated.h5ad genes.gtf <out>"""
import sys, os, hashlib, re
import numpy as np, pandas as pd, h5py, scipy.sparse as sp, scipy.io as sio

if len(sys.argv) != 5: sys.exit(__doc__)
META, H5, GTF, out = sys.argv[1:5]; mode = 'full'
GTF_MD5 = '97d0768dced6086008e6e2eee49e5665'   # genes.gtf of refdata-gex-GRCh38-2020-A
ERG_CUT, ETV1_CUT = 51.47405547702239, 37.18005452107064   # as luminal_labels.py
CHUNK = 20000
os.makedirs(out, exist_ok=True)

def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''): h.update(b)
    return h.hexdigest()

def save(path, writer):   # temp name keeps the extension (scipy mmwrite appends .mtx otherwise)
    root, ext = os.path.splitext(path); tmp = f'{root}.tmp{ext}'
    writer(tmp); assert os.path.getsize(tmp) > 0; os.replace(tmp, path)

## metadata and pseudobulk columns
cols = ['cell_id', 'library_id', 'study_id', 'patient_id', 'disease_state', 'disease_grade_category', 'cell_type', 'cluster_id',
        'luminal_subgroup', 'cluster_cnv_score', 'cluster_erg_cpm', 'cluster_etv1_cpm']
M = pd.read_csv(META, usecols=cols, dtype=str, keep_default_na=False)
assert M.cell_id.is_unique
assert ((M.cell_type == 'Luminal') == (M.cluster_id != '')).all(), 'every Luminal cell has a cluster_id and no other cell has one'
M['pb'] = np.where(M.cluster_id != '', M.cluster_id, M.library_id + '__' + M.cell_type.str.replace(' ', '_'))

lib_cols = ['library_id', 'study_id', 'patient_id', 'disease_state', 'disease_grade_category']
assert (M.groupby('library_id')[lib_cols[1:]].nunique() == 1).all().all(), 'one value per library'
lum = M[M.cluster_id != '']
assert (lum.groupby('cluster_id')[['library_id', 'luminal_subgroup', 'cluster_cnv_score', 'cluster_erg_cpm', 'cluster_etv1_cpm']].nunique() == 1).all().all()
K = lum.drop_duplicates('cluster_id')[['cluster_id'] + lib_cols + ['luminal_subgroup', 'cluster_cnv_score', 'cluster_erg_cpm', 'cluster_etv1_cpm']].copy()
K['num'] = K.cluster_id.str.replace(r'.*_c', '', regex=True).astype(int)
K = K.sort_values(['library_id', 'num']).drop(columns='num')
erg, etv1 = K.cluster_erg_cpm.astype(float), K.cluster_etv1_cpm.astype(float)
call = np.where(K.disease_state == 'mCRPC', 'none', np.where(erg >= ERG_CUT, 'ERG', np.where(etv1 >= ETV1_CUT, 'ETV', 'none')))
K['ets_call'] = call
K['batch_group'] = np.where(call != 'none', call, np.where(K.disease_state == 'mCRPC', 'mCRPC',
                   np.where(K.disease_state == 'primary_tumor', 'primary_other', 'non_tumor_other')))
K['cnv_reference'] = K.disease_state.isin(['normal', 'benign']) & (call == 'none')
K.insert(0, 'pseudobulk_id', K.cluster_id); K.insert(1, 'kind', 'luminal_cluster'); K['cell_type'] = 'Luminal'

non = M[M.cluster_id == '']
T = non.drop_duplicates('pb')[['pb'] + lib_cols + ['cell_type']].rename(columns={'pb': 'pseudobulk_id'}).sort_values(['library_id', 'cell_type'])
T.insert(1, 'kind', 'cell_type')
D = pd.concat([K, T], ignore_index=True, sort=False)
D = D[['pseudobulk_id', 'kind'] + lib_cols + ['cell_type', 'cluster_id', 'luminal_subgroup', 'batch_group', 'cnv_reference',
       'cluster_cnv_score', 'cluster_erg_cpm', 'cluster_etv1_cpm']]
assert D.pseudobulk_id.is_unique
col_of = pd.Series(np.arange(len(D)), index=D.pseudobulk_id)

## genes: h5ad var order, positions from the GTF
assert md5(GTF) == GTF_MD5
g = pd.read_csv(GTF, sep='\t', comment='#', header=None, usecols=[0, 2, 3, 4, 8], names=['chr', 'type', 'start', 'end', 'attr'], dtype={0: str})
g = g[g.type == 'gene']
g['gene_id'] = g.attr.str.extract(r'gene_id "([^"]+)"')[0]; g['gene_name'] = g.attr.str.extract(r'gene_name "([^"]+)"')[0]
with h5py.File(H5, 'r') as f:
    var_ids = f['var/gene_ids'][:].astype(str); var_names = f['var/_index'][:].astype(str)
    obs = f['obs/_index'][:].astype(str); ip = f['X/indptr'][:]
    shape = tuple(f['X'].attrs['shape']); assert f['X'].attrs['encoding-type'] == 'csr_matrix'
assert list(g.gene_id) == list(var_ids), 'GTF gene order equals h5ad var order'
G = pd.DataFrame({'gene_id': var_ids, 'gene_name': g.gene_name.values,
                  'chr': g.chr.values, 'start': g.start.values, 'end': g.end.values})
G.insert(0, 'row_name', pd.Index(G.gene_name).astype(str))
seen = {}; rn = []
for nm in G.gene_name:   # R make.unique(): second copy gets .1, then .2
    if nm in seen: seen[nm] += 1; rn.append(f'{nm}.{seen[nm]}')
    else: seen[nm] = 0; rn.append(nm)
G['row_name'] = rn; assert G.row_name.is_unique

## sum raw counts per pseudobulk, CHUNK cells at a time
pb_of_cell = pd.Series(M.pb.values, index=M.cell_id)
col = col_of.reindex(pb_of_cell.reindex(obs).values).values   # NaN = cell not in the metadata
assert np.isnan(col).sum() == shape[0] - len(M)
P = sp.csr_matrix((shape[1], len(D)), dtype=np.int64)
with h5py.File(H5, 'r') as f:
    for s in range(0, shape[0], CHUNK):
        e = min(s + CHUNK, shape[0]); c = col[s:e]; keep = ~np.isnan(c)
        if not keep.any(): continue
        a, b = ip[s], ip[e]
        X = sp.csr_matrix((f['X/data'][a:b].astype(np.int64), f['X/indices'][a:b], ip[s:e + 1] - a), shape=(e - s, shape[1]))
        rows = np.where(keep)[0]
        A = sp.csr_matrix((np.ones(len(rows), dtype=np.int64), (rows, c[keep].astype(np.int64))), shape=(e - s, len(D)))
        P = P + (X.T @ A).tocsr()
P = P.tocsc()
D['n_cells'] = M.groupby('pb').size().reindex(D.pseudobulk_id).values
D['n_umi'] = np.asarray(P.sum(axis=0)).ravel()
assert D.n_cells.sum() == len(M) and (D.n_cells > 0).all() and (D.n_umi > 0).all()

save(f'{out}/counts.mtx', lambda p: sio.mmwrite(p, P, field='integer'))
assert not (D.astype(str) == 'NA').any().any(), 'no literal NA values before NA is used as the missing-value mark'
D['cnv_reference'] = D.cnv_reference.map({True: 'TRUE', False: 'FALSE'})   # NaN (cell-type rows) -> NA
save(f'{out}/pseudobulks.csv', lambda p: D.to_csv(p, index=False, na_rep='NA'))
save(f'{out}/genes.csv', lambda p: G.to_csv(p, index=False))
print(mode, '| pseudobulks', len(D), '(luminal clusters', (D.kind == 'luminal_cluster').sum(), '; sample x cell type', (D.kind == 'cell_type').sum(), ')',
      '| genes', len(G), '| cells', len(M), '| UMIs', int(D.n_umi.sum()))
