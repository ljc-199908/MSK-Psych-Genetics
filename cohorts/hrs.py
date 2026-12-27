from pathlib import Path
import os,zipfile,re,io,subprocess,sys
import pandas as pd
D=Path('./registered_HRS')
def z(k):return zipfile.ZipFile(D/(k+'.zip'))
def check(d):
 d.columns=d.columns.str.lower()
 for k,w in [('hhid',6),('pn',3)]:
  v=d[k].astype(str).str.strip()
  assert v.str.fullmatch('[0-9]{1,'+str(w)+'}').all()
  d[k]=v.str.zfill(w)
 assert not d.duplicated(['hhid','pn']).any()
 return d
dictionary=z('h16sta').read('H16C_R.dct').decode('latin1')
k='HHID PN PC070 PC104 PC105 PC106'.split()
spec={name:(int(start)-1,int(start)-1+int(width)) for start,name,width in re.findall(r'_column\((\d+)\)\s+\w+\s+(\w+)\s+%(\d+)',dictionary)}
core=check(pd.read_fwf(io.BytesIO(z('h16da').read('H16C_R.da')),colspecs=[spec[i] for i in k],names=k,header=None,dtype=str))
assert len(core)==20912 and (core.pc104=='1').sum()==8596 and (core.pc106=='1').sum()==5575
def other(fn,nm,vs):
 k='HHID PN '+vs
 return check(pd.read_csv(z(fn).open(nm),usecols=k.split(),dtype=str))
trk=other('trk2022v2','trk2022tr_r.csv','PIWTYPE PPROXY QIWTYPE QPROXY QALIVE')
wt=other('Trk22_WeightsV2','wgts2022tr_r.csv','PWGTR SECU STRATUM')
cols='hhid pn hhidpn r13agey_e rasex raedyrs r13mstat raracem rahispan r13urbrur r13arthre r13proxy r14proxy r13iwstat r14iwstat r13cesd r14cesd r13cesdm r14cesdm r13hibpe r13diabe r13cancre r13lunge r13hearte r13stroke'.split()
with z('randhrs1992_2022v2_STATA').open('randhrs1992_2022v2.dta') as fp:
 r=pd.read_stata(fp,columns=cols,convert_categoricals=False,chunksize=4000)
 rand=check(pd.concat(list(r),ignore_index=True))
assert ((rand.hhid+rand.pn).astype('int64')==rand.hhidpn).all()
def join(a,b):
 k=['hhid','pn']
 d=a.merge(b,how='left',on=k,sort=False,validate='one_to_one',indicator=True)
 assert a[k].reset_index(drop=True).equals(d[k])
 print('matches',len(a),len(b),sum(d._merge=='both'))
 return d.drop(columns='_merge')
prior=z('h16sta').read('H16PR_R.dct').decode('latin1')
spec={name:(int(start)-1,int(start)-1+int(width)) for start,name,width in re.findall(r'_column\((\d+)\)\s+\w+\s+(\w+)\s+%(\d+)',prior)}
k='HHID PN PZ108'.split()
pr=check(pd.read_fwf(io.BytesIO(z('h16da').read('H16PR_R.da')),colspecs=[spec[i] for i in k],names=k,header=None,dtype=str))
d=join(join(join(join(core,pr),trk),wt),rand)
assert d.piwtype.isna().equals(d.secu.isna()) and d.piwtype.isna().equals(d.hhidpn.isna())
print('Core membership',d.piwtype.astype(float).eq(1).sum())
d=d.drop(columns=['hhid','pn','hhidpn'])
r=subprocess.run(['Rscript','--vanilla','hrs.R'],input=d.to_csv(index=False).encode(),stdout=subprocess.PIPE,stderr=subprocess.PIPE)
print(r.stdout.decode(errors='replace'))
if r.returncode:
 print('R error',r.stderr.decode(errors='replace')[-330:]);sys.exit(1)
