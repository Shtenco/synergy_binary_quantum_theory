"""Rigorous point certificates and an explicit high-spin tail interval.
No rank claim for integer layers not covered by the listed certificates.
"""
import json,time,sys
from pathlib import Path
from fractions import Fraction as F
import param_repair as p
H=Path(__file__).resolve().parent;out=H/'finite_tail_certificate.json'
res=json.loads(out.read_text()) if out.exists() else {'scope':__doc__,'points':[],'tails':[]}
start=time.time()
for n in [int(x) for x in sys.argv[1:]]:
 if any(z['n']==n for z in res['points']):continue
 p.setparam(F(1,2*n),F(1,2*n),2 if n==2 else None);rows=[]
 for i in range(8):
  z=p.group(i);assert z['certified_gap_lower']>0,(n,z);rows.append(z)
 res['points'].append({'n':n,'groups':rows,'min_gap':min(z['certified_gap_lower'] for z in rows)});out.write_text(json.dumps(res,indent=2)+'\n');print('point',n,res['points'][-1]['min_gap'],'elapsed',time.time()-start,flush=True)
if not res['tails']:
 for den in (16384,32768,65536):
  p.setparam(F(0),F(1,den));rows=[]
  try:
   for i in range(8):
    z=p.group(i);assert z['certified_gap_lower']>0,z;rows.append(z)
  except (AssertionError,ValueError) as e:
   print('tail interval too wide',den,str(e)[:400],flush=True);continue
  res['tails'].append({'interval':['0',f'1/{den}'],'n_min':den//2,'groups':rows,'min_gap':min(z['certified_gap_lower'] for z in rows)});out.write_text(json.dumps(res,indent=2)+'\n');print('tail',den,res['tails'][-1]['min_gap'],'elapsed',time.time()-start,flush=True);break
