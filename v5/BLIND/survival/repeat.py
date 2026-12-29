"""Recompute the main tables one at a time with NumPy and SciPy."""
import json,math,sys,runpy,os
from pathlib import Path
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[k]='1'
import numpy as np
root=Path(__file__).resolve().parent
def check(a,b,k):
 if type(a)==type(b)==dict and a.keys()==b.keys():
  for key in a:check(a[key],b[key],k+'/'+key)
 elif type(a)==type(b)==list and len(a)==len(b):
  for i,(l,r) in enumerate(zip(a,b)):check(l,r,k+'/'+str(i))
 elif type(a)==type(b)==float and math.isclose(a,b,abs_tol=2e-9,rel_tol=2e-6):return
 elif type(a)!=type(b) or a!=b:raise ValueError((k,str(a)[:110],str(b)[:110]))
def plain(d):
 return json.loads(json.dumps(d,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else v.tolist()))
def one(n):
 p=runpy.run_path(str(root/f's{n}.py'))
 d=p['compute']()
 check(plain(d),json.loads((root/f'{n}-data.json').read_text()),str(n))
 print('PASS',n,'main table',flush=True)
if __name__=='__main__':
 for n in (list(map(int,sys.argv[1:])) or range(651,725)):one(n)
