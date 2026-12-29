"""Recalculate before reading any stored answers. Requires NumPy."""
import os,sys,runpy,json,math,hashlib
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
import numpy as np
root=Path(__file__).resolve().parent

def compare(x,y,key):
    if isinstance(y,dict):
        if not isinstance(x,dict) or x.keys()!=y.keys():raise ValueError(key)
        for k in y:compare(x[k],y[k],key+'/'+k)
    elif isinstance(y,list):
        for i,(l,r) in enumerate(zip(x,y,strict=True)):compare(l,r,key+'/'+str(i))
    elif type(y) is float:
        if not math.isclose(x,y,rel_tol=2e-7,abs_tol=1e-11):raise ValueError((key,x,y))
    elif x!=y:raise ValueError((key,x,y))

def rebuild(n):
    source=root/('s%d.py'%n)
    app=runpy.run_path(str(source))
    x=app['compute']()
    x=json.loads(json.dumps(x,allow_nan=False))
    ref=root/('s%d.json'%n)
    compare(x,json.loads(ref.read_text()),str(n))
    app['audit'](x)
    rejected=0
    for bad in app['mutations'](x):
        try:app['audit'](bad)
        except ValueError:rejected+=1
        else:raise ValueError((n,'accepted damage'))
    if rejected<3:raise ValueError((n,'few controls'))
    print('PASS',n,'recomputed and rejected',rejected,'bad inputs',flush=True)

def isolated():
    """Only calculation programs are present in the child working directory."""
    import tempfile,subprocess,shutil
    with tempfile.TemporaryDirectory() as name:
        clean=Path(name)
        for n in range(604,623):
            shutil.copyfile(root/f's{n}.py',clean/f's{n}.py')
        shutil.copyfile(root.parent/'from_root.py',clean/'from_root.py')
        command="""import json,runpy
from pathlib import Path
if len(list(Path('.').iterdir()))!=20 or any(p.suffix!='.py' for p in Path('.').iterdir()):
    raise ValueError('unexpected input')
out={}
for n in range(604,623):
    out[str(n)]=runpy.run_path('s%d.py'%n)['compute']()
f=runpy.run_path('from_root.py')['derive']
out['roots']=[f(a,s) for a in [.3,.6,.87] for s in [.1,.5,.8]]
print(json.dumps(out,allow_nan=False))"""
        payload=subprocess.check_output([sys.executable,'-IB','-O','-c',command],cwd=clean,text=True,timeout=600)
        all_outputs=json.loads(payload)
    print('PASS | generated nineteen tables and nine directional tests before reference access',flush=True)
    for n in range(604,623):
        compare(all_outputs[str(n)],json.loads((root/f's{n}.json').read_text()),str(n))
    if any(abs(t[2]-4*math.sqrt(2))>1.e-11 for t in all_outputs['roots']):
        raise ValueError('root')
    print('PASS | isolated outputs agree with references',flush=True)


if __name__=='__main__':
    print('Python',sys.version.split()[0],'NumPy',np.__version__,flush=True)
    if sys.argv[1:]==['--isolated']:
        isolated()
        sys.exit(0)
    for n in list(map(int,sys.argv[1:])) or range(604,623):
        if not 604<=n<=622:raise ValueError(n)
        rebuild(n)
