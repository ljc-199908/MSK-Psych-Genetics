from pathlib import Path
import pandas as pd
from subprocess import run
import sys
root=Path(__file__).resolve().parents[1];n=root/'native';t=root/'tables'
def r(f):return pd.read_csv(f,sep='\t',float_precision='round_trip')
v=r(n/'local/regions.tsv');u=r(n/'local/uni.tsv');z=r(n/'cortex84.tsv')
assert len(v)==2495*12 and not v.duplicated(['msk','psych','LOC']).any() and len(u)==2495*7 and not u.duplicated(['trait','LOC']).any()
assert len(z)==84 and not z.duplicated(['trait','annotation']).any()
assert v.p.notna().equals(v.q.notna()) and z.p_positive.notna().equals(z.BH84.notna())
def save(d,f):d.to_csv(t/f,sep='\t',na_rep='NA',index=False)
save(v,'LAVA_factor_regions.tsv');save(u,'LAVA_factor_univariate.tsv');save(z,'Cortical_tau84.tsv')
print('tested LAVA',v.p.count(),'q<0.05',sum(v.q<.05))
print(v[v.q<.05].groupby(['msk','psych']).size())
print('tested tau',z.p_positive.count(),'BH84<.05',sum(z.BH84<.05))
old=r(root.parent/'instruments/SUBMISSION/SOURCE_DATA/SLDSC_ALL_PLANNED.tsv')
b=old[['trait','annotation','tau','tau_se','tau_q_BH84','status']].merge(z,on=['trait','annotation'],suffixes=('_old','_new'),validate='1:1',how='outer')
assert len(b)==84
save(b,'Cortex_old_vs_new.tsv')
ad=r(t/'LAVA_diagnoses_tested.tsv')
diag=ad[(ad.q_native<.05)&ad.trait1.isin(['KNEE_OA','HIP_OA'])&ad.trait2.eq('MDD_noUKBB')]
a=v[(v.q<.05)&v.msk.eq('MSKdg')&v.psych.eq('F4')].rename(columns={'msk':'trait1','psych':'trait2'})
k=['LOC','trait1','trait2']
x=pd.concat([a[k],diag[k]]).merge(pd.DataFrame({'pain':['MCP','Mixed']}),how='cross')
x['status']='unavailable';x['reason']='no validated trait correlation and sample overlap matrices for correlated HyPrColoc';x['posterior']=None
save(x,'HyPrColoc_eligibility.tsv')
print('HyPrColoc eligibility',len(x),'no tests')

