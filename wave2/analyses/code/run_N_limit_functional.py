#!/usr/bin/env python3
"""Run frozen N=1e9 gene-result sensitivity through identical pathway/tissue models."""
from pathlib import Path
import json,os,subprocess,time,traceback
O=Path(__file__).resolve().parents[1];D=O/"functional_cell";L=O/"logs"
traits=["MSKai","MSKbm","MSKdg","F2","F3","F4","F5","PAIN"]
def now():return time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime())
def atomic(p,obj):
 q=p.with_suffix(p.suffix+".tmp");q.write_text(json.dumps(obj,indent=2)+"\n");os.replace(q,p)
def run_stage(name,argv,outfile):
 receipt=D/(name+".command.json");log=L/(name+".log")
 if receipt.exists():
  prev=json.loads(receipt.read_text())
  if prev.get("exit_code")==0 and prev.get("status")=="COMPLETE" and prev.get("argv")==[str(x) for x in argv] and outfile.is_file() and outfile.stat().st_size>0:
   print(now(),"REUSE",name,flush=True);return prev
  raise RuntimeError("Existing incomplete/changed stage requires inspection: "+name)
 if outfile.exists() or log.exists():raise RuntimeError("Unreceipted output or log protected: "+name)
 rec={"name":name,"argv":[str(x) for x in argv],"started":now(),"pid":os.getpid(),"status":"RUNNING","output":str(outfile),"log":str(log)}
 atomic(receipt,rec);print(now(),"START",name,flush=True)
 with log.open("x") as f:
  p=subprocess.run(rec["argv"],stdout=f,stderr=subprocess.STDOUT,env={**os.environ,"OMP_NUM_THREADS":"2","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"})
 rec.update(ended=now(),exit_code=p.returncode)
 if p.returncode or not outfile.is_file() or outfile.stat().st_size==0:
  rec["status"]="FAILED";rec["reason"]="exit_nonzero_or_missing_output";atomic(receipt,rec);raise RuntimeError(name+" failed; see "+str(log))
 rec["status"]="COMPLETE";atomic(receipt,rec);return rec
def main():
 exe=O/"references/magma_official/magma_v1.10.zip.contents/magma"
 sets=D/"annotations/REACTOME_HUMAN_10_500.sets";cov=D/"annotations/GTEX54_ENTREZ.covar"
 assert all(p.is_file() for p in [exe,sets,cov]),"Missing MAGMA executable or frozen annotations"
 raw={t:D/"asymptotic_N1e9"/(t+".genes.raw") for t in traits}
 missing=[str(p) for p in raw.values() if not p.is_file() or p.stat().st_size==0]
 if missing:raise RuntimeError("N-limit gene raw inputs not complete: "+", ".join(missing))
 L.mkdir(exist_ok=True);records=[]
 for trait in traits:
  prefix=D/"asymptotic_N1e9"/trait
  out=Path(str(prefix)+"_reactome.gsa.out")
  records.append(run_stage("N_limit_pathway_"+trait,[exe,"--gene-results",raw[trait],"--set-annot",sets,"--out",str(prefix)+"_reactome"],out))
  out=Path(str(prefix)+"_gtex54.gsa.out")
  records.append(run_stage("N_limit_tissue_"+trait,[exe,"--gene-results",raw[trait],"--gene-covar",cov,"--model","condition-hide=Average","--out",str(prefix)+"_gtex54"],out))
 atomic(D/"N_LIMIT_FUNCTIONAL_RECEIPT.json",{"status":"COMPLETE","ended":now(),"traits":traits,"n_commands":len(records),"source":"asymptotic_N1e9 genes.raw","annotation_identity":"same Reactome and GTEx54+Average as working_N","N_interpretation":"fixed 1e9 sensitivity only; no alternate N selection"})
if __name__=="__main__":
 try:main()
 except Exception as e:
  atomic(D/"N_LIMIT_FUNCTIONAL_FAILURE.json",{"status":"FAILED","utc":now(),"error":str(e),"traceback":traceback.format_exc()});raise
