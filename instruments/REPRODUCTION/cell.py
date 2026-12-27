import sys, h5py, scdrs, anndata as ad, numpy as np, pandas as pd
from pathlib import Path
from multiprocessing import get_context
from statsmodels.stats.multitest import multipletests
S=Path("../wave2/analyses/functional_cell/scdrs")
print(scdrs.__version__,scdrs.method.__file__,flush=True)
assert scdrs.__version__=="1.0.3"
with h5py.File(S/"GSE255460_scDRS_preprocessed.h5ad","r") as f:
    obs=ad.io.read_elem(f['obs'])
    graph=ad.io.read_elem(f['obsp/connectivities'])
assert obs.index.is_unique and len(obs)==135448 and not obs.author_celltype.isna().any()
adata=ad.AnnData(obs=obs[['author_celltype']].copy(),obsp={'connectivities':graph})
Path('cells').mkdir(exist_ok=True)
def run(t):
    path=Path('cells')/(t+'.tsv')
    if path.exists():return pd.read_csv(path,sep='\t')
    with h5py.File(S/(t+'.fullscore.h5'),'r') as f:
        ids=pd.Index(f['cell_ID'][:].astype(str))
        cols=f['columns'][:].astype(str)
        assert ids.is_unique and len(ids)==len(obs) and set(ids)==set(obs.index)
        df=pd.DataFrame(f['scores'][:],index=ids,columns=cols).loc[obs.index]
    print('official group fit',t,df.shape,flush=True)
    assert len([x for x in cols if x.startswith('ctrl_norm_score')])==1000
    g=scdrs.method.downstream_group_analysis(adata,df,group_cols=['author_celltype'])['author_celltype'].reset_index()
    g.insert(0,'trait',t)
    g.to_csv(path.with_suffix('.part'),sep='\t',index=False)
    path.with_suffix('.part').rename(path)
    print('finished',t,flush=True)
    return g
with get_context('fork').Pool(8) as pool:
    all_=pd.concat(pool.map(run,['MSKai','MSKbm','MSKdg','F2','F3','F4','F5','PAIN']),ignore_index=True)
assert len(all_)==88 and not all_.duplicated(['trait','group']).any()
for key in ('assoc_mcp','hetero_mcp'):
    all_[key+'_BH88']=multipletests(all_[key],method='fdr_bh')[1]
    print(key,(all_[key+'_BH88']<.05).sum())
all_.to_csv('cell.tsv',sep='\t',index=False)
