"""Run with python3 -IB -O repeat.py in an environment with NumPy and SciPy."""
import json,sys,tempfile,subprocess,shutil,os,math
from pathlib import Path
base=Path(__file__).resolve().parent
def compare(x,y,key):
 if type(y)==list and type(x)==list and len(x)==len(y):
  for i,(p,q) in enumerate(zip(x,y)):compare(p,q,key+'/'+str(i))
 elif type(y)==dict and type(x)==dict and x.keys()==y.keys():
  for k in x:compare(x[k],y[k],key+'/'+k)
 elif type(y)==float and type(x) in (float,int) and math.isclose(x,y,rel_tol=2e-6,abs_tol=2e-9):return
 elif x!=y:raise ValueError((key,x,y))
worker="""
import runpy,sys,json,numpy as np
p=runpy.run_path(sys.argv[1])
d=p['compute']()
p['audit'](d)
count=0
if 'extra' in p:
 v=p['extra']()
 p['confirm'](v,d)
 if 'damaged' in p:
  try:p['confirm'](p['damaged'](v),d)
  except ValueError:count+=1
  else:raise ValueError('extra 649')
 for key in ([] if 'damaged' in p else ['sweeps','polar']):
  bad=p['extra']()
  bad[key].pop()
  try:p['confirm'](bad,d)
  except ValueError:count+=1
  else:raise ValueError('extra')
 v_out=v
for bad in (p.get('mutations') or p['mutants'])(d):
 try:p['audit'](bad)
 except ValueError:count+=1
 else:raise ValueError('mutation passed')
if 'extra' in p:d=dict(original=d,refinement=v_out)
if not count:raise ValueError('empty controls')
print(json.dumps([count,d],default=lambda v:v.item() if isinstance(v,np.generic) else v.tolist(),allow_nan=False))
"""
for n in range(644,651):
 with tempfile.TemporaryDirectory() as td:
  s='s%d.py'%n
  shutil.copyfile(base/s,Path(td)/s)
  env=dict(os.environ,OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1')
  count,d=json.loads(subprocess.check_output([sys.executable,'-IB','-O','-c',worker,s],cwd=td,env=env,timeout=120))
  if n in (646,649):
   compare(d.pop('refinement'),json.loads((base/('more.json' if n==646 else 'more649.json')).read_text()),'refinement')
   d=d['original']
  compare(d,json.loads((base/('s%d.json'%n)).read_text()),str(n))
  print('PASS',n,'fresh arrays and',count,'rejected alterations')
