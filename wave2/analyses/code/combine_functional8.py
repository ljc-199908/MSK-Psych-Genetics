#!/usr/bin/env python3
"""Complete functional source tables, no significance-based filtering."""
from pathlib import Path
import pandas as pd,numpy as np,json,io,time
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
O=Path(__file__).resolve().parents[1];D=O/"functional_cell";A=D/"annotations"
traits=["MSKai","MSKbm","MSKdg","F2","F3","F4","F5","PAIN"]
def read(path,key):
 lines=path.read_text().splitlines()
 starts=[i for i,x in enumerate(lines) if x.lstrip().split() and x.lstrip().split()[0]==key]
 assert len(starts)==1,(path,starts)
 return pd.read_csv(io.StringIO("\n".join(lines[starts[0]:])),sep="\\s+",dtype={key:str})
def adjust(df,p,group):
 valid=np.isfinite(df[p].astype(float));df["BH_ALL_ESTIMABLE"]=np.nan
 df.loc[valid,"BH_ALL_ESTIMABLE"]=multipletests(df.loc[valid,p],method="fdr_bh")[1]
 df["BONF_WITHIN_TRAIT"]=np.nan
 for tr,sub in df.groupby(group):
  ix=sub.index[np.isfinite(sub[p].astype(float))];df.loc[ix,"BONF_WITHIN_TRAIT"]=np.minimum(1,df.loc[ix,p]*len(ix))
 return df
loc=pd.read_csv(A/"NCBI37_UNIQUE_SYMBOL_ENTREZ.tsv",sep="\t",dtype=str)
symbol=loc.set_index("ENTREZID")["SYMBOL"];gs=[];pathways=[];tissues=[];pathways_limit=[];tissues_limit=[];stability=[]
for tr in traits:
 g=read(D/"working_N"/(tr+".genes.out"),"GENE");z=read(D/"asymptotic_N1e9"/(tr+".genes.out"),"GENE")
 g.insert(0,"trait",tr);g["SYMBOL"]=g["GENE"].map(symbol);g["STATUS"]="ESTIMATED_WORKING_N"
 z=z.rename(columns={"ZSTAT":"ZSTAT_N_LIMIT","P":"P_N_LIMIT"})
 joined=g.merge(z[["GENE","ZSTAT_N_LIMIT","P_N_LIMIT"]],on="GENE",how="outer",validate="one_to_one")
 joined["trait"]=tr;gs.append(joined)
 good=joined.dropna(subset=["ZSTAT","ZSTAT_N_LIMIT"])
 top=set(g.sort_values("ZSTAT",ascending=False).head(1000)["GENE"]);toplim=set(z.sort_values("ZSTAT_N_LIMIT",ascending=False).head(1000)["GENE"])
 stability.append(dict(trait=tr,genes=len(g),N_limit_genes=len(z),common_genes=len(good),spearman_Z=float(spearmanr(good["ZSTAT"],good["ZSTAT_N_LIMIT"]).statistic),max_absolute_Z_change=float(abs(good["ZSTAT"]-good["ZSTAT_N_LIMIT"]).max()),top1000_overlap=len(top&toplim),top1000_Jaccard=len(top&toplim)/len(top|toplim),interpretation="stability to N asymptotic limit does not prove true participant N or latent-model calibration"))
 for suffix,arr,arr_limit in [("_reactome.gsa.out",pathways,pathways_limit),("_gtex54.gsa.out",tissues,tissues_limit)]:
  f=read(D/"working_N"/(tr+suffix),"VARIABLE");f.insert(0,"trait",tr);arr.append(f)
  q=read(D/"asymptotic_N1e9"/(tr+suffix),"VARIABLE");q.insert(0,"trait",tr);arr_limit.append(q)
genes=adjust(pd.concat(gs,ignore_index=True),"P","trait")
genes.to_csv(D/"GENE_TRAIT_ALL.tsv.gz",sep="\t",index=False,compression="gzip")
pd.concat(gs,ignore_index=True).pivot(index="GENE",columns="trait",values="ZSTAT").to_csv(D/"GENE_TRAIT_Z_MATRIX.tsv",sep="\t")
p=adjust(pd.concat(pathways,ignore_index=True),"P","trait");p["TEST_DIRECTION"]="ONE_SIDED_POSITIVE_SET";p.to_csv(D/"REACTOME_TRAIT_ALL.tsv",sep="\t",index=False)
t=pd.concat(tissues,ignore_index=True)
assert not t["VARIABLE"].str.lower().eq("average").any()
assert all(t.groupby("trait").size()==54),t.groupby("trait").size().to_dict()
t=adjust(t,"P","trait");t["TEST_DIRECTION"]="TWO_SIDED_COVARIATE";t.to_csv(D/"GTEX54_TRAIT_ALL432.tsv",sep="\t",index=False)
p_limit=adjust(pd.concat(pathways_limit,ignore_index=True),"P","trait")
p_limit["TEST_DIRECTION"]="ONE_SIDED_POSITIVE_SET"
t_limit=pd.concat(tissues_limit,ignore_index=True)
assert not t_limit["VARIABLE"].str.lower().eq("average").any()
assert all(t_limit.groupby("trait").size()==54),t_limit.groupby("trait").size().to_dict()
t_limit=adjust(t_limit,"P","trait")
t_limit["TEST_DIRECTION"]="TWO_SIDED_COVARIATE"
p_limit.to_csv(D/"REACTOME_TRAIT_N_LIMIT_ALL.tsv",sep="\t",index=False)
t_limit.to_csv(D/"GTEX54_TRAIT_N_LIMIT_ALL432.tsv",sep="\t",index=False)
def sensitivity_comparison(primary,limit,layer):
 cols=["trait","VARIABLE","BETA","P","BH_ALL_ESTIMABLE"]
 j=primary[cols].merge(limit[cols],on=["trait","VARIABLE"],how="outer",suffixes=("_WORKING","_N_LIMIT"),validate="one_to_one",indicator=True)
 j.insert(0,"layer",layer)
 for col in ["BETA_WORKING","BETA_N_LIMIT","P_WORKING","P_N_LIMIT","BH_ALL_ESTIMABLE_WORKING","BH_ALL_ESTIMABLE_N_LIMIT"]:
  j[col]=pd.to_numeric(j[col],errors="coerce")
 j["FDR_COMPARISON"]="NOT_COMPARABLE"
 ok=np.isfinite(j["BH_ALL_ESTIMABLE_WORKING"]) & np.isfinite(j["BH_ALL_ESTIMABLE_N_LIMIT"])
 a=j.loc[ok,"BH_ALL_ESTIMABLE_WORKING"]<.05;b=j.loc[ok,"BH_ALL_ESTIMABLE_N_LIMIT"]<.05
 j.loc[ok,"FDR_COMPARISON"]=np.where(a & b,"BOTH_LT_0.05",np.where(a,"WORKING_ONLY_LT_0.05",np.where(b,"N_LIMIT_ONLY_LT_0.05","NEITHER_LT_0.05")))
 summary=[]
 for tr in traits:
  x=j[j["trait"]==tr];valid=np.isfinite(x["BETA_WORKING"]) & np.isfinite(x["BETA_N_LIMIT"])
  z=x.loc[valid];direc=(z["BETA_WORKING"]!=0)&(z["BETA_N_LIMIT"]!=0);zd=z.loc[direc]
  fdr=x["FDR_COMPARISON"].value_counts().to_dict()
  summary.append(dict(layer=layer,trait=tr,working_rows=int((x["_merge"]!="right_only").sum()),N_limit_rows=int((x["_merge"]!="left_only").sum()),common_finite_beta=len(z),pearson_beta=float(z["BETA_WORKING"].corr(z["BETA_N_LIMIT"])) if len(z)>=2 else np.nan,spearman_beta=float(spearmanr(z["BETA_WORKING"],z["BETA_N_LIMIT"]).statistic) if len(z)>=2 else np.nan,direction_comparable=len(zd),direction_agree=int((np.sign(zd["BETA_WORKING"])==np.sign(zd["BETA_N_LIMIT"])).sum()),direction_agreement_fraction=float((np.sign(zd["BETA_WORKING"])==np.sign(zd["BETA_N_LIMIT"])).mean()) if len(zd) else np.nan,FDR_both=fdr.get("BOTH_LT_0.05",0),FDR_working_only=fdr.get("WORKING_ONLY_LT_0.05",0),FDR_N_limit_only=fdr.get("N_LIMIT_ONLY_LT_0.05",0),FDR_neither=fdr.get("NEITHER_LT_0.05",0),FDR_not_comparable=fdr.get("NOT_COMPARABLE",0)))
 return j,summary
pc,ps=sensitivity_comparison(p,p_limit,"Reactome")
tc,ts=sensitivity_comparison(t,t_limit,"GTEx54")
pd.concat([pc,tc],ignore_index=True).to_csv(D/"N_LIMIT_FUNCTIONAL_COMPARISON_ALL.tsv",sep="\t",index=False)
pd.DataFrame(ps+ts).to_csv(D/"N_LIMIT_FUNCTIONAL_STABILITY_BY_TRAIT.tsv",sep="\t",index=False)
pd.DataFrame(stability).to_csv(D/"N_SENSITIVITY_STABILITY_ALL8.tsv",sep="\t",index=False)
receipt=dict(status="COMPLETE",utc=time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),traits=traits,gene_tests=int(np.isfinite(genes["P"]).sum()),pathway_tests=int(np.isfinite(p["P"]).sum()),tissue_tests=int(np.isfinite(t["P"]).sum()),gene_BH05=int((genes["BH_ALL_ESTIMABLE"]<.05).sum()),pathway_BH05=int((p["BH_ALL_ESTIMABLE"]<.05).sum()),tissue_BH05=int((t["BH_ALL_ESTIMABLE"]<.05).sum()),tissue_positive_BH05=int(((t["BH_ALL_ESTIMABLE"]<.05)&(t["BETA"]>0)).sum()),tissue_inverse_BH05=int(((t["BH_ALL_ESTIMABLE"]<.05)&(t["BETA"]<0)).sum()),test_directions="GTEx covariates two-sided; Reactome sets positive one-sided. Negative expression association is not clinical protection.",N_interpretation="Exploratory working-scale estimates; fixed large-N limit sensitivity, not physical sample N validation",cell_receipt=str(D/"scdrs/RUN_RECEIPT.json"),cell_analysis_state="NOT_ASSESSED_BY_GENE_FUNCTIONAL_TABLE_AGGREGATOR",cell_receipt_exists_at_aggregation=(D/"scdrs/RUN_RECEIPT.json").exists(),N_limit_functional_receipt=str(D/"N_LIMIT_FUNCTIONAL_RECEIPT.json"),N_limit_pathway_tests=int(np.isfinite(p_limit["P"]).sum()),N_limit_tissue_tests=int(np.isfinite(t_limit["P"]).sum()),N_limit_family="BH across all eight estimable tests per layer; separate from primary",matrices="full estimable genes/sets/tissues retained; missing is not null")
(D/"FUNCTIONAL_TABLES_RECEIPT.json").write_text(json.dumps(receipt,indent=2)+"\n")
print(json.dumps(receipt,indent=2))
