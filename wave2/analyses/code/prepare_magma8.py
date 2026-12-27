#!/usr/bin/env python3
"""Whole published GWAS -> method-matched MAGMA input. Original inputs read-only."""
from pathlib import Path
from collections import Counter
import csv,gzip,io,json,math,os,sys,tarfile,time,zipfile,hashlib
O=Path(__file__).resolve().parents[1]/"functional_cell"; W=O.parent;R=W.parents[1]
SPECS=[("MSKai","MSK_MSKai",87689),("MSKbm","MSK_MSKbm",815643),("MSKdg","MSK_MSKdg",1131013),("F2","PSYCH_F2_SchizophreniaBipolar",127202),("F3","PSYCH_F3_Neurodevelopmental",84760),("F4","PSYCH_F4_Internalizing",1637337),("F5","PSYCH_F5_SubstanceUse",313395),("PAIN","PAIN_MULTIDIM_EUR",None)]
def atomic(p,x):
 q=p.with_suffix(p.suffix+".tmp");q.write_text(json.dumps(x,indent=2)+"\n");q.replace(p)
def stamp():return time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime())
def num(s):
 try:return float(s)
 except (ValueError,TypeError):return float("nan")
def stream(src):
 if src.suffix==".zip":
  z=zipfile.ZipFile(src);mem=[x for x in z.infolist() if not x.is_dir()];assert len(mem)==1
  return io.TextIOWrapper(z.open(mem[0])),z
 if src.name.endswith(".tar.gz"):
  z=tarfile.open(src,"r:gz");mem=next(x for x in z if x.isfile())
  return io.TextIOWrapper(z.extractfile(mem)),z
 return gzip.open(src,"rt"),None
def main():
 O.mkdir(exist_ok=True);out=O/"whole_gwas";out.mkdir(exist_ok=True)
 bims=list((W/"references/magma_official").rglob("g1000_eur.bim"));assert len(bims)==1,bims
 ref={};dups=set()
 with bims[0].open() as f:
  for line in f:
   ch,s,cm,bp,a,b=line.split()
   if not ch.isdigit() or not 1<=int(ch)<=22 or len(a)!=1 or len(b)!=1 or a not in "ACGT" or b not in "ACGT":continue
   if s in ref:dups.add(s)
   else:ref[s]=(int(ch),int(bp),a,b)
 for s in dups:del ref[s]
 print(stamp(),"REFERENCE",len(ref),flush=True)
 C=str.maketrans("ACGT","TGCA")
 for trait,folder,N in SPECS:
  receipt=out/(trait+".json")
  if receipt.exists():
   old=json.loads(receipt.read_text());assert old["status"]=="COMPLETE";print("REUSE",trait,flush=True);continue
  dest=out/(trait+".pval");tmp=out/(trait+".unfiltered.tmp")
  assert not dest.exists() and not tmp.exists(),"Existing incomplete writer needs inspection"
  files=list((R/"data/raw"/folder).glob("*.zip" if trait.startswith("MSK") else "*.tar.gz" if trait=="PAIN" else "*.tsv.gz"));assert len(files)==1,files
  src=files[0];seen=set();dup=set();ct=Counter();nmin=float("inf");nmax=0
  f,z=stream(src)
  with f, tmp.open("w",newline="") as h:
   rd=csv.DictReader(f,delimiter="\t");wr=csv.writer(h,delimiter="\t",lineterminator="\n")
   wr.writerow(["SNP","P","N","CHR","BP","A1","A2","SOURCE_AF","SOURCE_BETA","SOURCE_SE","SOURCE_Z","P_RULE"])
   for r in rd:
    ct["source_rows"]+=1
    if ct["source_rows"]%1000000==0:
     atomic(out/(trait+".checkpoint.json"),dict(utc=stamp(),trait=trait,counts=dict(ct)))
     print(stamp(),trait,ct["source_rows"],flush=True)
    s=r.get("MarkerName") if trait=="PAIN" else r.get("SNP")
    if s not in ref:ct["not_in_method_reference"]+=1;continue
    if s in seen:dup.add(s)
    seen.add(s)
    try:ch=int(r["CHR"]);bp=int(r["hg19_bp"] if trait=="PAIN" else r["BP"])
    except (TypeError,ValueError):ct["bad_coordinate"]+=1;continue
    rc,rp,ra,rb=ref[s]
    if (ch,bp)!=(rc,rp):ct["reference_coordinate_mismatch"]+=1;continue
    a,b=(r["Allele1"].upper(),r["Allele2"].upper()) if trait=="PAIN" else (r["A1"].upper(),r["A2"].upper())
    if (a,b)==(ra,rb):mode="direct"
    elif (a,b)==(rb,ra):mode="swap"
    elif (a.translate(C),b.translate(C))==(ra,rb):mode="complement"
    elif (a.translate(C),b.translate(C))==(rb,ra):mode="complement_swap"
    else:ct["reference_allele_mismatch"]+=1;continue
    af=num(r["Freq1"] if trait=="PAIN" else r["EAF"] if trait.startswith("MSK") else r["MAF"])
    if not math.isfinite(af) or not .01<=af<=.99 or (not trait.startswith("MSK") and trait!="PAIN" and af>.5):ct["source_maf_filter"]+=1;continue
    beta,se=num(r["BETA"]),num(r["SE"]);zz=num(r["Zscore"]) if trait=="PAIN" else beta/se if math.isfinite(se) and se>0 else float("nan")
    pp=num(r["P"]);nn=num(r["Weight"]) if trait=="PAIN" else num(r.get("N",N)) if trait.startswith("MSK") else N
    if not (math.isfinite(beta) and math.isfinite(se) and se>0 and math.isfinite(zz) and math.isfinite(nn) and nn>1):ct["bad_effect_or_N"]+=1;continue
    rule="published"
    if pp==0:
     pp=max(1e-300,math.erfc(abs(zz)/math.sqrt(2)));rule="normal_Z_reconstruction_source_zero";ct[rule]+=1
    if not (math.isfinite(pp) and 0<pp<=1):ct["bad_P"]+=1;continue
    ct["reference_align_"+mode]+=1;ct["valid_before_duplicate_removal"]+=1
    nmin=min(nmin,nn);nmax=max(nmax,nn)
    wr.writerow([s,repr(pp),repr(nn),ch,bp,a,b,af,beta,se,zz,rule])
  if z:z.close()
  ct["duplicate_reference_rsids"]=len(dup)
  with tmp.open() as f,dest.open("w",newline="") as h:
   rd=csv.DictReader(f,delimiter="\t");wr=csv.DictWriter(h,fieldnames=rd.fieldnames,delimiter="\t",lineterminator="\n");wr.writeheader()
   for r in rd:
    if r["SNP"] in dup:ct["duplicate_rows_dropped"]+=1;continue
    wr.writerow(r);ct["output_rows"]+=1
  assert ct["output_rows"]>100000
  digest=hashlib.sha256()
  with dest.open("rb") as h:
   for b in iter(lambda:h.read(1048576),b""):digest.update(b)
  atomic(receipt,dict(status="COMPLETE",trait=trait,utc=stamp(),source=str(src),source_bytes=src.stat().st_size,reference=str(bims[0]),reference_unique_autosomal_snps=len(ref),counts=dict(ct),output=str(dest),sha256=digest.hexdigest(),N_min=nmin,N_max=nmax,N_semantics="published factor working N / README implied N / METAL Weight; not verified physical participant total",MHC="included",palindromes="included after position and unordered allele compatibility",source_ancestry="accepted European summary-statistic release",build="GRCh37",P="published P; source zero reconstructed from Z and bounded at 1e-300",n_sensitivity="same P+LD, N=1e9 fixed asymptotic-limit sensitivity"))
  print(stamp(),"COMPLETE",trait,ct["output_rows"],flush=True)
  # Temporary table retained until final scoped cleanup; no source deletion.
if __name__=="__main__":main()
