from pathlib import Path
import pandas as pd
import re,hashlib
w=Path(__file__).resolve().parents[1];t=w/'tables';n=w/'native'
def read(f):return pd.read_csv(f,sep='\t',float_precision='round_trip')
def out(x,k):x.to_csv(t/k,index=False,sep='\t',na_rep='NA')
hashes=re.findall(r'(?m)^([0-9a-f]{64})  (\S+)',(w/'internal/terminal_transfer.txt').read_text())
assert len(hashes)==5
for sha,name in hashes:assert hashlib.sha256((n/name).read_bytes()).hexdigest()==sha
for file,src in [('LAVA_factor_regions.tsv','local/regions.tsv'),('LAVA_factor_univariate.tsv','local/uni.tsv'),('Cortical_tau84.tsv','cortex84.tsv')]:
 pd.testing.assert_frame_equal(read(t/file),read(n/src),check_exact=True)
v=read(t/'LAVA_factor_regions.tsv')
d=read(t/'LAVA_diagnoses_tested.tsv')
a=v[(v.msk=='MSKdg')&(v.psych=='F4')&(v.q<.05)].copy()
a['at_rho_boundary']=a.rho.abs().eq(1)
assert len(a)==92 and a.rho.gt(0).all() and a.at_rho_boundary.sum()==1
for trait in ['KNEE_OA','HIP_OA']:
 z=d[(d.trait1==trait)&(d.trait2=='MDD_noUKBB')].copy()
 keys=['LOC','CHR','START','STOP']
 hit=z[z.q_native<.05]
 same=a.merge(hit,on=keys,validate='1:1')
 assert len(same)==len(set(a.LOC)&set(hit.LOC))
 print(trait,len(hit),'also nominated in dg-F4',len(same),'positive',sum(same.rho_y>0),'negative',sum(same.rho_y<0))
 a=a.merge(z[keys+['rho','q_native']].rename(columns={'rho':trait+'_MDD_rho','q_native':trait+'_MDD_q48'}),on=keys,how='left',validate='1:1')
out(a,'Focal_regions_diagnostic_context.tsv')
k=['LOC','trait1','trait2','pain']
x=read(t/'HyPrColoc_eligibility.tsv')[k].copy()
assert len(x)==230 and not x.duplicated(k).any()
x['in_budget']=x.trait1.eq('MSKdg')
assert x.in_budget.sum()==184
x['status']='deferred_by_cap'
x['reason']='230 combinations exceed cap 200; entire diagnosis layers deferred'
x.loc[x.in_budget,'status']='unavailable'
x.loc[x.in_budget,'reason']='no validated trait correlation and sample overlap matrices for correlated HyPrColoc'
x['posterior']=None
out(x,'HyPrColoc_eligibility.tsv')
b=read(t/'Cortex_old_vs_new.tsv')
assert len(b)==84 and b.tau_new.notna().all() and b.tau_old.notna().sum()==70
print(b[b.tau_old.isna()].groupby('annotation').size())
print('newly estimable and BH84',sum(b.tau_old.isna()&(b.BH84<.05)))
print('overlap threshold changes',sum(b.tau_old.notna()&((b.tau_q_BH84<.05)!=(b.BH84<.05))))
assert {Path(line.split()[1]).name.split('.')[0] for line in (n/'tau/inputs.sha256').read_text().splitlines() if line.strip()}==set(b.trait)
