#!/usr/bin/env python3
"""GSE255460 existing raw counts -> eight trait scDRS; run inside G1 broker job."""
from pathlib import Path
import os,sys,json,time,gc,traceback,urllib.request,zipfile,hashlib
O=Path(__file__).resolve().parents[1];D=O/"functional_cell";S=D/"scdrs";S.mkdir(exist_ok=True)
def atom(p,x):
 q=p.with_suffix(p.suffix+".tmp");q.write_text(json.dumps(x,indent=2)+"\n");q.replace(p)
def now():return time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime())
def checkpoint(stage,**kw):atom(S/"checkpoint.json",dict(stage=stage,utc=now(),pid=os.getpid(),**kw));print(now(),stage,kw,flush=True)
def load_code():
 root=O/"references/scdrs_v1.0.3b";archive=O/"references/scdrs_v1.0.3b.zip"
 if not root.exists():
  if not archive.exists():
   u="https://codeload.github.com/martinjzhang/scDRS/zip/refs/tags/v1.0.3b"
   with urllib.request.urlopen(u,timeout=90) as f,archive.with_suffix(".partial").open("wb") as h:
    for b in iter(lambda:f.read(1048576),b""):h.write(b)
   archive.with_suffix(".partial").replace(archive)
  with zipfile.ZipFile(archive) as z:
   assert z.testzip() is None
   # No archive path extraction; only allow intended package and license as flat relative members.
   root.mkdir()
   for x in z.infolist():
    parts=Path(x.filename).parts
    if len(parts)>=2 and (parts[1]=="scdrs" or parts[1] in ("LICENSE","README.md","setup.py")):
     rel=Path(*parts[1:]);assert ".." not in rel.parts
     dst=root/rel
     if x.is_dir():dst.mkdir(parents=True,exist_ok=True)
     else:dst.parent.mkdir(parents=True,exist_ok=True);dst.write_bytes(z.read(x))
  atom(root/"SOURCE_RECEIPT.json",dict(tag="v1.0.3b",url="https://github.com/martinjzhang/scDRS/tree/v1.0.3b",sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),modified=False))
 sys.path.insert(0,str(root))
load_code()
import numpy as np,pandas as pd,scipy.sparse as sp,scanpy as sc,anndata,scdrs,h5py
from statsmodels.stats.multitest import multipletests
assert np.__version__.startswith("1.26.") and scdrs.__version__=="1.0.3"
A=Path("./references/atlas/attempt2")
traits=["MSKai","MSKbm","MSKdg","F2","F3","F4","F5","PAIN"]
def prepare():
 target=S/"GSE255460_scDRS_preprocessed.h5ad"
 if target.exists() and (S/"PREPROCESS_RECEIPT.json").exists():
  checkpoint("REUSE_PREPROCESSED")
  ad=sc.read_h5ad(target)
  mean=ad.uns["SCDRS_PARAM"]["COV_GENE_MEAN"]
  if isinstance(mean,pd.DataFrame):
   assert list(mean.columns)==["value"]
   ad.uns["SCDRS_PARAM"]["COV_GENE_MEAN"]=mean["value"]
  assert isinstance(ad.uns["SCDRS_PARAM"]["COV_GENE_MEAN"],pd.Series)
  return ad
 checkpoint("RECONSTRUCT_RAW")
 rec=json.loads((A/"receipt.json").read_text());assert rec["status"]=="COMPLETE" and rec["aggregate_all_209_units_all_genes"]=="PASS"
 obs=pd.read_csv(A/"accepted_metadata.tsv.gz",sep="\t");genes=pd.read_csv(A/"HVG_ALL_GENES.tsv",sep="\t")["gene"].astype(str)
 assert len(obs)==rec["cells"] and len(genes)==rec["genes"] and genes.is_unique
 assert obs["literal_count_column_ID"].is_unique
 obs["source_matrix_row"]=np.arange(len(obs));obs=obs.set_index("literal_count_column_ID",drop=False)
 ptr=np.load(A/"gene_major_indptr.npy",mmap_mode="r")
 data=np.memmap(A/"gene_major_counts.bin",dtype="uint32",mode="r")
 indices=np.memmap(A/"gene_major_indices.bin",dtype="int32",mode="r")
 assert len(data)==rec["nonzero"] and ptr[-1]==len(data) and len(ptr)==len(genes)+1 and len(indices)==len(data)
 X=sp.csr_matrix((data,indices,ptr),shape=(len(genes),len(obs))).T.tocsr()
 total=np.asarray(X.sum(axis=1)).ravel()
 assert np.array_equal(total,np.load(A/"cell_totals.npy")) and np.all(total>0)
 ad=anndata.AnnData(X=X,obs=obs,var=pd.DataFrame(index=genes));ad.obs["source_total_UMI"]=total
 before=ad.shape
 sc.pp.filter_cells(ad,min_genes=200);sc.pp.filter_genes(ad,min_cells=3)
 assert ad.obs["author_celltype"].notna().all() and ad.obs["author_celltype"].nunique()==11, "Frozen 11 cell types not retained after QC"
 ad.layers["counts"]=ad.X.copy();ad.X=ad.X.astype("float32")
 sc.pp.normalize_total(ad,target_sum=10000);sc.pp.log1p(ad)
 # Freeze one common testable and expressed gene universe across all eight MAGMA inputs.
 mp=pd.read_csv(D/"annotations/NCBI37_UNIQUE_SYMBOL_ENTREZ.tsv",sep="\t",dtype=str).set_index("ENTREZID")["SYMBOL"]
 common=None;coverage={}
 for tr in traits:
  gg=pd.read_csv(D/"working_N"/(tr+".genes.out"),sep=r"\s+",comment="#",dtype={"GENE":str})
  symbols=set(gg["GENE"].map(mp).dropna()) & set(ad.var_names)
  coverage[tr]=len(symbols);common=symbols if common is None else common & symbols
 assert len(common)>=5000,("Common testable gene coverage insufficient",len(common))
 ad=ad[:,[g for g in ad.var_names if g in common]].copy()
 pd.DataFrame({"SYMBOL":ad.var_names}).to_csv(S/"COMMON_TESTABLE_EXPRESSED_GENES.tsv",sep="\t",index=False)
 atom(S/"COMMON_BACKGROUND_RECEIPT.json",dict(status="FROZEN_BY_COVERAGE_ONLY",common_genes=len(common),trait_detectable_gene_counts=coverage,rule="Intersection of all8 MAGMA tested genes and RNA expressed genes; no P-value/rank threshold; CP10K normalization before gene-universe subsetting"))
 # Original library is one donor/region library; no redundant donor/region dummies.
 cov=pd.get_dummies(ad.obs["original_library_ID"],prefix="library",drop_first=True,dtype=float)
 cov["log_total_UMI"]=np.log1p(ad.obs["source_total_UMI"].astype(float))
 cov["log_total_UMI"]=(cov["log_total_UMI"]-cov["log_total_UMI"].mean())/cov["log_total_UMI"].std()
 cov["CONST"]=1.
 assert np.linalg.matrix_rank(cov.to_numpy())==cov.shape[1]
 cov.to_csv(S/"COVARIATES.tsv.gz",sep="\t",compression="gzip")
 ad.obs.groupby(["source_declared_patient_key","original_library_ID","source_region","author_celltype"],observed=True).size().rename("n_cells").reset_index().to_csv(S/"DONOR_CELLTYPE_COMPOSITION.tsv",sep="\t",index=False)
 # Same accepted cells/order and same count source: reuse frozen geometry, not gene scores.
 pca=np.load(A/"PCA30.npy",mmap_mode="r");assert pca.shape==(rec["cells"],30)
 ad.obsm["X_pca"]=np.asarray(pca[ad.obs["source_matrix_row"].to_numpy(),:20])
 checkpoint("NEIGHBORS",cells=ad.n_obs,genes=ad.n_vars)
 # Reuse the documented attempt2 CSR-array compatibility adapter; exact sparse values are asserted.
 sys.path.insert(0,str(A))
 from neighbor_compat import install as install_neighbor_compat, state as neighbor_compat_state
 install_neighbor_compat()
 sc.pp.neighbors(ad,n_neighbors=15,n_pcs=20,random_state=0)
 checkpoint("NEIGHBORS_COMPLETE",compatibility=dict(neighbor_compat_state))
 coords=pd.read_csv(A/"CELL_ATLAS_COORDINATES_FEATURES.tsv.gz",sep="\t",usecols=["literal_count_column_ID","UMAP1","UMAP2"]).set_index("literal_count_column_ID")
 assert set(ad.obs_names).issubset(coords.index)
 ad.obsm["X_umap"]=coords.loc[ad.obs_names,["UMAP1","UMAP2"]].to_numpy()
 checkpoint("SCDRS_PREPROCESS")
 scdrs.pp.preprocess(ad,cov=cov,copy=False)
 # Column-compressed representation accelerates repeated gene slices without altering values/statistics.
 ad.X=ad.X.tocsc()
 # AnnData 0.11 cannot write a pandas Series inside uns; round-trip as a one-column frame.
 gene_mean=ad.uns["SCDRS_PARAM"]["COV_GENE_MEAN"]
 assert isinstance(gene_mean,pd.Series)
 ad.uns["SCDRS_PARAM"]["COV_GENE_MEAN"]=gene_mean.to_frame(name="value")
 try:ad.write_h5ad(target,compression="gzip",compression_opts=1)
 finally:ad.uns["SCDRS_PARAM"]["COV_GENE_MEAN"]=gene_mean
 atom(S/"PREPROCESS_RECEIPT.json",dict(status="COMPLETE",before=list(before),after=list(ad.shape),raw_count_source=str(A),source_receipt=str(A/"receipt.json"),matrix_order="validated literal_count_column_ID",covariates=list(cov.columns),donors=int(ad.obs["source_declared_patient_key"].nunique()),celltypes=int(ad.obs["author_celltype"].nunique()),neighbors="15 neighbors from source-matched existing PCA first20; UMAP reused only for display",normalization="CP10K log1p; full detected genes, no HVG score restriction",scdrs_tag="v1.0.3b",package_version=scdrs.__version__,numpy=np.__version__,scanpy=sc.__version__,anndata=anndata.__version__))
 return ad
def geary_fast(ad,vals):
 g=ad.obsp["connectivities"].astype(np.float64);x=np.asarray(vals,dtype=np.float64);n=len(x)
 row=np.asarray(g.sum(axis=1)).ravel();col=np.asarray(g.sum(axis=0)).ravel()
 numerator=(n-1)*(np.dot(row+col,x*x)-2*np.dot(x,g.dot(x)))
 denominator=2*g.sum()*np.sum((x-x.mean())**2)
 return numerator/denominator
def main():
 ad=prepare()
 # Numerical equivalence check on real count-derived graph before using vectorized exact formula.
 graph=ad.obsp["connectivities"].tocsr();visited={0};queue=[0]
 for node in queue:
  for neighbor in graph.indices[graph.indptr[node]:graph.indptr[node+1]]:
   if int(neighbor) not in visited:visited.add(int(neighbor));queue.append(int(neighbor))
   if len(queue)>=150:break
  if len(queue)>=150:break
 ii=np.array(queue,dtype=int);sub=ad[ii].copy();vv=np.sin(np.arange(len(ii))/7.)
 old=scdrs.method.gearys_c(sub,vv);fast=geary_fast(sub,vv)
 assert np.isfinite(old) and np.isclose(old,fast,rtol=1e-10,atol=1e-10),(old,fast)
 atom(S/"GEARY_EQUIVALENCE.json",dict(official=float(old),vectorized=float(fast),tolerance=1e-10,change="algebraically equivalent sparse quadratic form; no change to graph or null"))
 scdrs.method.gearys_c=geary_fast
 mapping=pd.read_csv(D/"annotations/NCBI37_UNIQUE_SYMBOL_ENTREZ.tsv",sep="\t",dtype=str);mapping=mapping.set_index("ENTREZID")["SYMBOL"]
 groups=[]
 for trait in traits:
  done=S/(trait+".receipt.json")
  if done.exists():
   rr=json.loads(done.read_text());assert rr["status"]=="COMPLETE"
   groups.append(pd.read_csv(S/(trait+".group.tsv"),sep="\t"));continue
  checkpoint("SCORE_TRAIT",trait=trait)
  genes=pd.read_csv(D/"working_N"/(trait+".genes.out"),sep=r"\s+",comment="#",dtype={"GENE":str})
  genes["SYMBOL"]=genes["GENE"].map(mapping);genes=genes[genes["SYMBOL"].notna() & genes["SYMBOL"].isin(ad.var_names)]
  genes=genes.sort_values(["ZSTAT","GENE"],ascending=[False,True]).drop_duplicates("SYMBOL").head(1000)
  assert len(genes)==1000 and np.isfinite(genes["ZSTAT"]).all() and (genes["ZSTAT"]>0).all()
  genes.to_csv(S/(trait+".selected_genes.tsv"),sep="\t",index=False)
  score=scdrs.score_cell(ad,genes["SYMBOL"].tolist(),gene_weight=genes["ZSTAT"].to_numpy(),n_ctrl=1000,weight_opt="vs",return_ctrl_norm_score=True,random_seed=0,verbose=True)
  assert score.shape[0]==ad.n_obs and score.index.equals(ad.obs_names)
  assert np.isfinite(score.to_numpy()).all()
  score.iloc[:,:6].to_csv(S/(trait+".score.tsv.gz"),sep="\t",compression="gzip")
  with h5py.File(S/(trait+".fullscore.h5"),"w") as h:
   h.create_dataset("scores",data=score.to_numpy(dtype="float32"),chunks=(min(1024,ad.n_obs),score.shape[1]),compression="gzip",compression_opts=1)
   h.create_dataset("cell_ID",data=score.index.to_numpy(dtype="S"));h.create_dataset("columns",data=np.array(score.columns,dtype="S"))
  checkpoint("GROUP_TRAIT",trait=trait)
  g=scdrs.method.downstream_group_analysis(ad,score,group_cols=["author_celltype"])["author_celltype"].reset_index()
  g.insert(0,"trait",trait);g.to_csv(S/(trait+".group.tsv"),sep="\t",index=False);groups.append(g)
  tmp=ad.obs[["source_declared_patient_key","author_celltype"]].join(score[["norm_score","pval"]])
  tmp.groupby(["source_declared_patient_key","author_celltype"],observed=True).agg(n_cells=("norm_score","size"),mean_score=("norm_score","mean"),median_score=("norm_score","median"),q95_score=("norm_score",lambda x:x.quantile(.95))).reset_index().to_csv(S/(trait+".donor_celltype_scores.tsv"),sep="\t",index=False)
  atom(done,dict(status="COMPLETE",utc=now(),cells=ad.n_obs,genes_used=len(genes),controls=1000,seed=0,groups=len(g),N_caveat="MAGMA working-scale gene weights; evaluate fixed N-limit sensitivity",fullscore_format="HDF5 scores float32 + cell_ID + columns; complete cell/control table server-only"))
  del score;gc.collect()
 allg=pd.concat(groups,ignore_index=True)
 assert len(allg)==88 and (allg.groupby("trait").size().reindex(traits,fill_value=0)==11).all(), "Expected all 8 x 11 group results"
 for key in ["assoc_mcp","hetero_mcp"]:
  keep=np.isfinite(allg[key]);allg[key+"_BH88"]=np.nan
  # Preserve the prespecified 88-test denominator when some statistics are unavailable.
  observed=allg.loc[keep,key].to_numpy(dtype=float)
  if len(observed):
   padded=np.concatenate([observed,np.ones(88-len(observed))])
   allg.loc[keep,key+"_BH88"]=multipletests(padded,method="fdr_bh")[1][:len(observed)]
 allg.to_csv(S/"CELLTYPE_TRAIT_ALL88.tsv",sep="\t",index=False)
 atom(S/"RUN_RECEIPT.json",dict(status="COMPLETE",utc=now(),traits=traits,group_tests=len(allg),family="8 traits x all11 original author celltypes; association/heterogeneity separate BH",interpretation="raw trait genetic localization; no pain-independent/case-control/donor causal inference"))
 checkpoint("COMPLETE",group_tests=len(allg))
if __name__=="__main__":
 try:main()
 except Exception as e:
  checkpoint("FAILED",error=str(e),traceback=traceback.format_exc());raise
