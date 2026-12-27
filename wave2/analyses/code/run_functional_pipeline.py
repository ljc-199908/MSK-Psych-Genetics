#!/usr/bin/env python3
"""Detached G1 functional pipeline; broker admission is required at launch."""
from pathlib import Path
import subprocess,json,os,time,traceback,hashlib
O=Path(__file__).resolve().parents[1];D=O/"functional_cell";L=O/"logs";L.mkdir(exist_ok=True)
def atomic(p,x):
 q=p.with_suffix(p.suffix+".tmp");q.write_text(json.dumps(x,indent=2)+"\n");q.replace(p)
def now():return time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime())
def run(name,args,success_path=None):
 receipt=D/(name+".command.json")
 if receipt.exists():
  old=json.loads(receipt.read_text())
  if old.get("exit_code")==0 and (not success_path or Path(success_path).exists()):print("REUSE",name,flush=True);return
  raise RuntimeError("Existing failed/incomplete stage needs inspection: "+name)
 rec=dict(name=name,argv=[str(a) for a in args],started=now(),pid=os.getpid(),status="RUNNING")
 atomic(receipt,rec)
 print(now(),"START",name,flush=True)
 with (L/(name+".log")).open("w") as log:
  p=subprocess.run([str(a) for a in args],stdout=log,stderr=subprocess.STDOUT,env={**os.environ,"OMP_NUM_THREADS":"4","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"})
 rec.update(exit_code=p.returncode,ended=now(),status="COMPLETE" if p.returncode==0 else "FAILED")
 atomic(receipt,rec)
 if p.returncode:raise RuntimeError(name+" failed; inspect log")
 if success_path:assert Path(success_path).exists(),success_path
def main():
 D.mkdir(exist_ok=True);m=O/"references/magma_official"
 exe=m/"magma_v1.10.zip.contents/magma"
 bims=list(m.rglob("g1000_eur.bim"));assert len(bims)==1,bims
 pref=str(bims[0])[:-4]
 run("functional_annotations",["Rscript",O/"code/prepare_functional_annotations.R",O],D/"annotations/GTEX54_ENTREZ.covar")
 run("whole_gwas_magma8_prepare",["python3",O/"code/prepare_magma8.py"],D/"whole_gwas/PAIN.json")
 ann=D/"magma_annotation"
 run("magma_annotate",[exe,"--annotate","window=10,10","--snp-loc",bims[0],"--gene-loc",m/"NCBI37.3.zip.contents/NCBI37.3.gene.loc","--out",ann],str(ann)+".genes.annot")
 for mode in ["working_N","asymptotic_N1e9"]:
  (D/mode).mkdir(exist_ok=True)
  for trait in ["MSKai","MSKbm","MSKdg","F2","F3","F4","F5","PAIN"]:
   pr=D/mode/trait;pval=D/"whole_gwas"/(trait+".pval")
   flag="ncol=N" if mode=="working_N" else "N=1000000000"
   run("magma_"+mode+"_"+trait,[exe,"--bfile",pref,"synonyms=0","--pval",pval,"use=SNP,P",flag,"duplicate=drop","--gene-annot",str(ann)+".genes.annot","--gene-model","snp-wise=mean","--out",pr],str(pr)+".genes.out")
   if mode=="working_N":
    run("magma_pathway_"+trait,[exe,"--gene-results",str(pr)+".genes.raw","--set-annot",D/"annotations/REACTOME_HUMAN_10_500.sets","--out",str(pr)+"_reactome"],str(pr)+"_reactome.gsa.out")
    run("magma_tissue_"+trait,[exe,"--gene-results",str(pr)+".genes.raw","--gene-covar",D/"annotations/GTEX54_ENTREZ.covar","--model","condition-hide=Average","--out",str(pr)+"_gtex54"],str(pr)+"_gtex54.gsa.out")
 atomic(D/"MAGMA_PIPELINE_RECEIPT.json",dict(status="COMPUTED",ended=now(),stages="8 genes + 8 competitive Reactome + 8 GTEx54 + 8 fixed N-limit sensitivity",remaining="complete matrices/adjustments, scientific interpretation, scDRS and author delivery",source_N_limit="exploratory working N, not verified participant totals"))
 print(now(),"MAGMA8_COMPUTED",flush=True)
if __name__=="__main__":
 try:main()
 except Exception as e:
  atomic(D/"MAGMA_PIPELINE_FAILURE.json",dict(status="FAILED",utc=now(),error=str(e),traceback=traceback.format_exc()));raise
