#!/usr/bin/env python3
"""Control-plane validation for future LAVA joint 48. No scientific fitting."""
import csv,hashlib,json,math
from pathlib import Path
STATES={'ADMITTED','HOLD','NOT_APPLICABLE'}
def read_pairs(p):
 with open(p,newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
 pairs=[(r['msk'],r['psy']) for r in rows]
 if len(pairs)!=48 or len(set(pairs))!=48:raise ValueError('expected fixed 48 unique pairs')
 if len({x for x,y in pairs})!=8 or len({y for x,y in pairs})!=6:raise ValueError('expected 8 by 6')
 return pairs
def validate(c,pairs):
 if c.get('contract_state')!='LOCKED':raise ValueError('contract must be root locked')
 traits=c.get('traits',{});expected={x for p in pairs for x in p}
 if set(traits)!=expected:raise ValueError('must describe all 14 traits')
 for trait,x in traits.items():
  if x.get('status') not in STATES:raise ValueError('PENDING or invalid trait state '+trait)
  if not x.get('scientific_basis'):raise ValueError('missing root scientific basis '+trait)
  if x['status']=='ADMITTED':
   if x.get('type')!='binary':raise ValueError('binary phenotype required '+trait)
   for k in ('cases','controls'):
    if not isinstance(x.get(k),(int,float)) or not math.isfinite(x[k]) or x[k]<=0:raise ValueError('invalid '+k+' '+trait)
   for k in ('input','receipt'):
    if not isinstance(x.get(k),str) or not Path(x[k]).is_absolute() or not Path(x[k]).is_file():raise ValueError('missing actual '+k+' '+trait)
   receipt=json.loads(Path(x['receipt']).read_text())
   lava=receipt.get('outputs',{}).get('LAVA',{})
   status=lava.get('status')
   if receipt.get('trait')!=trait or Path(lava.get('file','')).resolve()!=Path(x['input']).resolve() or lava.get('rows',0)<=0:raise ValueError('method receipt mismatch '+trait)
   if status=='REFERENCE_MATCHED_PTSDSAMPLE_HEADER_CAUTION':
    if trait!='PTSD_casecontrol_EUR' or x.get('case_fraction_policy')!='PUBLISHED_HEADER_WORKING_APPROXIMATION' or x.get('acknowledged_header_body_discrepancy') is not True or x.get('N_total_policy')!='SOURCE_PER_VARIANT_N_TOTAL':raise ValueError('PTSD caution requires exact explicit policy and acknowledgment')
    if (x['cases'],x['controls'])!=(137136,1085746) or (receipt.get('LAVA_case_count'),receipt.get('LAVA_control_count'))!=(137136,1085746):raise ValueError('PTSD published header counts mismatch')
   elif status!='REFERENCE_MATCHED_METHOD_GATE_PENDING':raise ValueError('method receipt status not admitted '+trait)
   nd=receipt.get('N_distributions_before_reference',{}).get('LAVA',{})
   if not isinstance(nd.get('min'),(int,float)) or not math.isfinite(nd['min']) or nd['min']<=0:raise ValueError('method N range invalid '+trait)
 if c.get('univ_threshold')!=.05/2495:raise ValueError('wrong fixed screen')
 if c.get('n_loci')!=2495 or c.get('overlap_mode')!='LDSC_INTERCEPT_CORRELATION':raise ValueError('wrong locus or overlap identity')
 return [x for x in traits if traits[x]['status']=='ADMITTED']
def seed(locus,a,b,base=20261116):
 bts=hashlib.sha256(('LAVA48|%s|%s|%s|%s'%(base,locus,a,b)).encode()).digest()
 return 1+int.from_bytes(bts[:8],'big')%(2**31-2)
def bh(rows):
 order=sorted(range(len(rows)),key=lambda i:rows[i]);q=[None]*len(rows);best=1
 for j in range(len(order)-1,-1,-1):
  i=order[j];best=min(best,rows[i]*len(order)/(j+1));q[i]=best
 return q
def add_fdr(rows,terminal):
 for r in rows:r['q_48_family']=None;r['q_pair_secondary']=None
 if not terminal:return rows
 ix=[i for i,r in enumerate(rows) if r['status']=='BIVARIATE_ESTIMATED']
 for i in ix:
  p=rows[i]['bivar_p']
  if not isinstance(p,(float,int)) or not math.isfinite(p) or not 0<=p<=1:raise ValueError('invalid p')
 for i,q in zip(ix,bh([rows[i]['bivar_p'] for i in ix])):rows[i]['q_48_family']=q
 for pair in set(rows[i]['pair'] for i in ix):
  k=[i for i in ix if rows[i]['pair']==pair]
  for i,q in zip(k,bh([rows[i]['bivar_p'] for i in k])):rows[i]['q_pair_secondary']=q
 return rows
def overlap_subset(labels,rows,admitted):
 import numpy as np
 if len(labels)!=len(set(labels)) or set(rows)!=set(labels) or not set(admitted)<=set(labels):raise ValueError('overlap labels')
 m=np.array([[float(rows[a][labels.index(b)]) for b in admitted] for a in admitted])
 if not np.isfinite(m).all() or not np.allclose(m,m.T,atol=1e-10) or not np.allclose(np.diag(m),1,atol=1e-10):raise ValueError('overlap symmetry or diagonal')
 eig=np.linalg.eigvalsh(m)
 if eig.min() < -1e-8:raise ValueError('overlap not PSD')
 return m,eig

def reference_gate(receipt,prefix):
 if receipt.get('status')!='COMPLETE' or not receipt.get('panel_prefix') or Path(receipt['panel_prefix']).resolve()!=Path(prefix).resolve():raise ValueError('reference receipt/status/prefix mismatch')
