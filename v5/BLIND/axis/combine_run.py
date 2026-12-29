"""Fixed-position Gaussian with a positive canonical moment. No release-time adjustment."""
from pathlib import Path
import numpy as np
from combine import a,b,seed,OLD
from forward import frames,build
from pulse_read import need,zeros,winding
import subprocess,sys,json,hashlib
from clean_read import velocity_chart,root2,canon,moment_at_pole
def run(dest,tag,h,delta,T,div=5,project=True,pad=0.):
    m,n=2*np.ceil((np.array([54.,72.])+pad)/(2*h)-1.e-10).astype(int)
    steps=round(T*div/h);st=round(.9*div/h)
    need(steps%st==0 and abs(steps*h/div-T)<1.e-10,'steps')
    r=np.arange(m+1)*h;z=np.arange(-n,n)*h;t=np.linspace(0,T,steps+1)
    y=seed(r,z,OLD,delta)
    file=dest/(tag+'.ini')
    out=dest/(tag+'.bin')
    y.tofile(file)
    args=(m,len(z),h,T/steps,a,steps,st,0.,1,2+int(not project))
    try:subprocess.run([str((dest/'run').resolve()),str(file),str(out),*map(str,args)],check=True)
    finally:file.unlink(missing_ok=True)
    np.savez(dest/(tag+'.grid.npz'),r=r,z=z,t=t,stride=st)
    return r,z,t,st
def census(work,tag):
    with np.load(work/(tag+'.grid.npz'),allow_pickle=False)as data:
        r,z,t,st=[data[a] for a in ('r','z','t','stride')]
    ax=[];tr=[]
    for j,time,row,line in frames(work/(tag+'.bin'),r,z,t,st):
        ax.append(line)
        if row is None:continue
        obs,q=row
        poles=zeros(r,z,q)
        n=q[...,0]+1j*q[...,1]
        inside=int(winding(n[0])); outside=int(winding(n[-1]))
        need(outside-inside==sum(p['degree']for p in poles),'index sum')
        tr.append(dict(t=float(time),zero=poles,**obs))
    return dict(onset=zeros(t,z,np.asarray(ax)),history=tr)
def batch(dest,tasks):
    dest.mkdir(exist_ok=True,parents=True)
    build(dest/'run')
    for args in tasks:
        tag=args[0]
        print('launch',args,flush=True)
        run(dest,*args)
        row=census(dest,tag)
        print(tag,row['onset'],np.round([b*row['history'][0]['P']-row['history'][0]['W'],
          row['history'][-1]['minD'],row['history'][-1]['min_dot']],7),
          [len(j['zero'])for j in row['history']],flush=True)
if __name__=='__main__':batch(Path(sys.argv[1]),[json.loads(s)for s in sys.argv[2:]])
