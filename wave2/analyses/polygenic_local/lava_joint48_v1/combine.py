#!/usr/bin/env python3
"""Combine only all 2495 terminal shard exports; no partial FDR."""
import csv,json,sys
from pathlib import Path
from contract_tools import add_fdr,bh
p=Path(sys.argv[1]);summary=json.loads((p/'EXPORT_RECEIPT.json').read_text())
if summary.get('terminal_shards')!=2495 or summary.get('identity')!=json.loads((p/'prepared.json').read_text())['identity']:raise SystemExit('HOLD: incomplete/identity mismatch')
def read(n):
 with (p/n).open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
b=read('BIVAR_ALL.tsv');u=read('UNIV_ALL.tsv')
if len(b)!=48*2495 or len(u)!=14*2495:raise SystemExit('HOLD grid incomplete')
if len({(r['LOC'],r['pair']) for r in b})!=len(b) or len({(r['LOC'],r['trait']) for r in u})!=len(u):raise SystemExit('HOLD duplicate grid cell')
for r in b:r['bivar_p']=float(r['bivar_p']) if r['status']=='BIVARIATE_ESTIMATED' else None
add_fdr(b,True)
for r in b:r['q_48_outside_MHC_sensitivity']=None
eligible=[i for i,r in enumerate(b) if r['status']=='BIVARIATE_ESTIMATED' and not (int(r['CHR'])==6 and int(r['START'])<=35000000 and int(r['STOP'])>=25000000)]
for i,q in zip(eligible,bh([b[i]['bivar_p'] for i in eligible])):b[i]['q_48_outside_MHC_sensitivity']=q
with (p/'BIVAR_FDR.tsv').open('x',newline='') as f:
 w=csv.DictWriter(f,fieldnames=b[0],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(b)
(p/'COMBINE_RECEIPT.json').write_text(json.dumps({'status':'COMBINED','family':'BH all estimable bivariate tests across fixed 48 pairs','per_pair':'secondary BH','bivar_rows':len(b),'univ_rows':len(u),'identity':summary['identity']},indent=2)+'\n')
