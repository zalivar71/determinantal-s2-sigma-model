"""Cauchy data and bare forward executable. No profile, fitted branch or detection imports."""
from pathlib import Path
import math
import subprocess
import numpy as np

HERE=Path(__file__).resolve().parent
A=.25


def build(path):
    subprocess.run(['clang++','-std=c++17','-Wall','-Wextra','-O3','-ffp-contract=off',
                    str(HERE/'meridian.cpp'),'-o',str(path)],check=True)


def pulse(r,z,latitude=.95,phase=.62,speed=.77):
    R=r[:,None]
    t=latitude*np.exp(-.5*((z/2.3)**2+(R/9.5)**2))
    E=phase*np.exp(-.5*((z/3.6)**2+(R/13.5)**2))
    p=z*E
    ct,st=np.cos(t),np.sin(t)
    cp,sp=np.cos(p),np.sin(p)
    # Exact lab velocity. No grid derivative, reference radius or fitted velocity.
    u=speed*t*z/2.3**2
    v=A-speed*E*(1-(z/3.6)**2)
    return np.stack((ct*cp,ct*sp,st,-u*st*cp-v*ct*sp,-u*st*sp+v*ct*cp,u*ct),axis=-1)


def velocity(r,z,scale,nu=1/16,c=.5):
    u=r[:,None]/scale
    w=z/scale
    d=u*u+w*w
    x=np.clip((np.sqrt(d)-1.3)/.3,0.,1.)
    # Smooth cutoff. The constant parts are exact in floating point.
    def flat(v):
        return np.exp(-1/np.maximum(v,1.e-12))
    h=(1+(1-d)*.25+nu*w*(1-d)**2)*flat(1-x)/(flat(x)+flat(1-x))
    zero=h*0
    return np.stack((1+zero,zero,zero,zero,A*(1-h),c*h),axis=-1)


def launch(folder,name,h=.3,T=36.,div=5,pad=0.,correct=True,shifted=True,blind=False,
           steps=None,kind='pulse',detail=False,**kw):
    if not name.isalnum():raise ValueError('name')
    folder=Path(folder)
    if kind in ('pulse','collision'):
        bounds=((54.+pad,72.+pad) if kind=='pulse' else (57.6+pad,75.6+pad))
        steps=round(T*div/h)
        stride=round(.9*div/h)
        if abs(steps*h/div-T)>1.e-9 or steps%stride:raise ValueError('grid')
    elif kind=='velocity':
        bounds=(1.6*kw['scale']+6.,)*2
        stride=steps
    else:raise ValueError('kind')
    m,n=[2*math.ceil(p/(2*h)) for p in bounds]
    dt=T/steps
    r=np.arange(m+1)*h
    z=np.arange(-n,n)*h
    if kind=='collision':
        from pair_input import collision
        x=collision(r,z,**kw)
    else:
        x=(velocity if kind=='velocity' else pulse)(r,z,**kw)
    tmp=folder/(name+'.ini')
    out=folder/(name+'.bin')
    flags=2+int(not correct)+4*int(blind)
    args=(m,len(z),h,dt,A,steps,stride,0.,int(shifted),flags)
    if detail:args+= (folder/(name+'.detail'),)
    x.tofile(tmp)
    try:
        subprocess.run([str((folder/'run').resolve()),str(tmp),str(out),*map(str,args)],check=True)
    finally:
        tmp.unlink(missing_ok=True)
    return out,r,z,np.linspace(0,T,steps+1),stride


def frames(out,r,z,t,stride):
    with out.open('rb') as f:
        for j,time in enumerate(t):
            row=None
            if j%stride==0:
                obs=np.fromfile(f,count=9)
                state=np.fromfile(f,count=len(r)*len(z)*6).reshape(len(r),len(z),6)
                row=(dict(zip('W P Q D dot minD min_dot norm tangent'.split(),map(float,obs))),state)
            axis=np.fromfile(f,count=len(z)*6).reshape(len(z),6)
            if row is not None and not np.array_equal(row[1][0],axis):
                raise ArithmeticError('mismatched streams')
            yield j,float(time),row,axis
        if f.read(1):raise ArithmeticError('binary layout')


RUNS={
    'start':dict(h=.45), 'middle':dict(h=.30), 'end':dict(h=.225),'small':dict(h=.18),
    'clock':dict(h=.3,div=10),'pad':dict(h=.3,pad=9.),
    'noproject':dict(h=.3,correct=False),'other':dict(h=.3,shifted=False),
    'flip':dict(h=.3,latitude=-.95), 'nophase':dict(h=.3,phase=0.),
    'flat':dict(h=.3,latitude=0.),'neither':dict(h=.3,latitude=0.,phase=0.),
    'soft':dict(h=.3,latitude=.95/2,phase=.62/2),
    'slight':dict(h=.3,latitude=.95*.97,phase=.62*.97),
    'still':dict(h=.3,speed=0.),'blind':dict(h=.30,blind=True),
}


def make(folder,keys):
    folder=Path(folder)
    folder.mkdir(exist_ok=True,parents=True)
    build(folder/'run')
    for k in keys:
        case=RUNS[k]
        print(k,flush=True)
        result=launch(folder,k,**case)
        out,r,z,t,stride=result
        # The executable exits before any measurement on its data.
        np.savez(folder/(k+'.grid.npz'),r=r,z=z,t=t,stride=stride)
        print(k,out.stat().st_size,flush=True)


if __name__=='__main__':
    import sys
    make(sys.argv[1],sys.argv[2:] or list(RUNS))
