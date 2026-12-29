"""Optional expensive reproductions. Run using Python -IB -O."""
from pathlib import Path
import tempfile,subprocess,shutil,sys,json,os
root=Path(__file__).resolve().parent
def need(test,label):
 if not test:raise ValueError(label)
def main(which):
 source={'recross':'jr_recross.py','oscillation':'jr_osc.py'}[which]
 with tempfile.TemporaryDirectory() as name:
  base=Path(name)
  core=base/'motion';core.mkdir()
  (base/'axis').mkdir()
  shutil.copyfile(root.parent/'axis'/'meridian.cpp',base/'axis'/'meridian.cpp')
  for f in root.glob('*.py'):
   if f.name!='regenerate.py':shutil.copyfile(f,core/f.name)
  dest=base/'fresh.json'
  env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1')
  env.pop('PYTHONPATH',None)
  subprocess.run([sys.executable,'-B','-O',source,str(dest)],cwd=core,env=env,check=True)
  result=json.loads(dest.read_text())
  ref=json.loads((root/source.replace('_','-').replace('.py','.json')).read_text())
  for r,b in zip(result,ref,strict=True):
   for k in ('a','v','h','T','eps','kick','taper','dt'):
    if k in b:need(abs(r[k]-b[k])<1e-10,k)
   if which=='recross':
    for m,n in zip(r['events'],b['events'],strict=True):need(abs(m[0]-n[0])<.01,'event time')
    for s,t in zip(r['states'],b['states'],strict=True):
     need(abs(s['t']-t['t'])<1e-8 and s['D']>.24 and s['theta']<11,'resolved samples')
     for radius in ('6','9','12'):
      need(abs(s['balls'][radius][0]-t['balls'][radius][0])<.03,'work')
     for x,y in zip(s['loops'],t['loops'],strict=True):
      need(abs(x[3]-y[3])<1e-6 and abs(x[0]-y[0])<.01,'contour')
   else:
    need(max(abs(x-y)for x,y in zip(r['root'],b['root'],strict=True))<1e-5,'frequency')
    for s,t in zip(r['series'],b['series'],strict=True):
     need(abs(s['factor']-t['factor'])<.002 and abs(s['t']-t['t'])<1e-9,'growth')
  print('PASS | full release comparison',which)
if __name__=='__main__':main(sys.argv[1])
