#!/usr/bin/env python3
"""Validate explicit root lock and freeze inputs before any future broker admission."""
import csv,hashlib,json,os,sys
import numpy as np
from pathlib import Path
from contract_tools import validate,read_pairs,seed,overlap_subset,reference_gate
root=Path(__file__).resolve().parents[2];here=Path(__file__).resolve().parent
if len(sys.argv)!=2:raise SystemExit('usage: prepare.py root_LOCKED_contract.json')
contract=Path(sys.argv[1]).resolve();c=json.loads(contract.read_text());pairfile=root/'global48/DISEASE_MATRIX_CONTRACT.tsv';pairs=read_pairs(pairfile);admitted=validate(c,pairs)
if not admitted:raise SystemExit('HOLD: no admitted traits')
required=('reference_prefix','loci_file','input_info','work_dir')
if any(not c.get(k) or not Path(c[k]).is_absolute() for k in required):raise SystemExit('absolute paths required')
work=Path(c['work_dir']);work.mkdir(parents=True,exist_ok=True);(work/'shards').mkdir(exist_ok=True)
resume=root/'references/LAVA_RESUME_RECEIPT.json'
rr=json.loads(resume.read_text())
reference_gate(rr,c['reference_prefix'])
small=[resume,contract,pairfile,Path(c['loci_file']),root/'polygenic_local/lava_overlap_v1/JOINT15_INTERCEPT_CORRELATION.tsv',root/'polygenic_local/lava_overlap_v1/RUN_RECEIPT.json',Path(c['input_info']),here/'runner.R',here/'shard_state.R',here/'prepare.py',here/'combine.py',here/'contract_tools.py',here/'writer_gate.py',here/'manual_once.py',here/'run_inner.sh']+[Path(c['traits'][t]['receipt']) for t in admitted]
big=[Path(c['traits'][t]['input']) for t in admitted]+[Path(c['reference_prefix']+'_chr'+str(ch)+s) for ch in range(1,23) for s in ('.info','.bcor')]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
identity={'sha256':{str(p):sha(p) for p in small},'large_stats':{str(p):{'size':p.stat().st_size,'mtime_ns':p.stat().st_mtime_ns} for p in big}}
digest=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
f=work/'IDENTITY.json'
if f.exists():
 if json.loads(f.read_text())!={'identity':digest,'inputs':identity}:raise SystemExit('HOLD identity differs')
else:
 with f.open('x') as o:json.dump({'identity':digest,'inputs':identity},o,indent=2)
info=list(csv.DictReader(open(c['input_info']),delimiter='\t'))
if {r['phenotype'] for r in info}!=set(admitted):raise SystemExit('input info must exactly match admitted traits')
for r in info:
 t=c['traits'][r['phenotype']]
 if Path(r['filename']).resolve()!=Path(t['input']).resolve() or float(r['cases'])!=t['cases'] or float(r['controls'])!=t['controls']:raise SystemExit('input info disagrees with root lock')
source=root/'polygenic_local/lava_overlap_v1/JOINT15_INTERCEPT_CORRELATION.tsv'
with source.open(newline='') as f:rr=list(csv.reader(f,delimiter='\t'))
labels=rr[0][1:];rows={r[0]:r[1:] for r in rr[1:]}
mat,eigs=overlap_subset(labels,rows,admitted)
overlap=work/'OVERLAP_ADMITTED.tsv'
text='\t'+'\t'.join(admitted)+'\n'+''.join(a+'\t'+'\t'.join(format(float(x),'.17g') for x in row)+'\n' for a,row in zip(admitted,mat))
if overlap.exists() and overlap.read_text()!=text:raise SystemExit('HOLD overlap changed')
if not overlap.exists():overlap.write_text(text)
new={**c,'overlap_file':str(overlap),'identity':digest,'admitted':admitted,'all_traits':list(c['traits']),'pair_file':str(pairfile)}
def immutable(path,content):
 if path.exists():
  if path.read_text()!=content:raise SystemExit('frozen generated file differs')
 else:
  with path.open('x') as o:o.write(content)
immutable(work/'prepared.json',json.dumps(new,indent=2)+'\n')
import io
buf=io.StringIO(newline='');w=csv.writer(buf,delimiter='\t',lineterminator='\n');w.writerow(['index','pair_index','seed'])
for i in range(1,2496):
 for j,(a,b) in enumerate(pairs,1):w.writerow([i,j,seed(i,a,b)])
immutable(work/'seed_grid.tsv',buf.getvalue())
print('PREPARED ONLY',digest,'admitted',len(admitted))

immutable(work/'GENERATED_SHA256.json',json.dumps({'prepared':sha(work/'prepared.json'),'seeds':sha(work/'seed_grid.tsv'),'overlap':sha(overlap)},sort_keys=True)+'\n')

immutable(work/'OVERLAP_QA.json',json.dumps({'labels':admitted,'min_eigenvalue':float(eigs.min()),'source':str(source),'mode':'cov2cor intercept; no repair'},indent=2)+'\n')
