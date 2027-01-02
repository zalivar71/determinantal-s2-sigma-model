from pathlib import Path
import math as m
import json
import runpy
import numpy as np

p=Path(__file__).resolve().parents[1]
src=runpy.run_path(str(Path(__file__).with_name('s1041.py')))
a=.6
b=m.sqrt(1-a*a)
mu=a/b
v=src['v']
s=m.sqrt(1-v*v)
U=b*v
e=np.eye(3)

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(t,x):
    n,q,r=src['jet'](t,x)
    return n,(q-r)/2,(q+r)/2

def test_gap():
    def gap(n,g,pi):
        y=g[:,0]
        z=n[2]
        C=e+g @ g.T
        H=m.sqrt(np.linalg.det(C)+pi @ C @ pi)
        w=H-a*np.cross(n,pi)[2]-b
        support=a*(v*np.cross(n,y)[2]-z*m.sqrt(s*s-z*z)*y[2])/(1-z*z)
        return w+U*(pi @ y)-support
    worst=0.
    losses=[]
    for i in range(1,29):
        x=i/10
        n,y,u=jet(0,x)
        g=np.column_stack([mu*y,np.zeros((3,2))])
        worst=max(worst,abs(gap(n,g,mu*u)))
        g[:,1]=.12*np.cross(n,e[2])
        losses.append(gap(n,g,mu*u))
        t=.03*m.sin(2*x)
        rot=np.array([[m.cos(t),-m.sin(t),0],[m.sin(t),m.cos(t),0],[0,0,1]])
        g[:,1]=0
        g[:,0]+=.06*mu*m.cos(2*x)*np.cross(e[2],n)
        losses.append(gap(rot @ n,rot @ g,rot @ (mu*u)))
    return [float(worst),float(min(losses))]

def pair():
    N=512
    dx=4./N
    x=(np.arange(N)+.5)*dx
    n,y,u=np.stack([jet(0,mu*t) for t in x],axis=1)
    Y=mu*y
    pi=mu*u
    vel=a*u
    rows=np.stack([-Y]+[np.cross(i,n) for i in e]+[x[:,None]*vel])
    def bump(z):
        f=np.zeros_like(z)
        inside=abs(z)<1
        f[inside]=np.exp(1-1/(1-z[inside]**2))
        return f
    mask=bump((x-1.6)/1.57)[:,None]
    basis=rows*mask
    def apply(R,z):
        return dx*np.einsum('ijk,jk->i',R,z)
    def energy(z):
        return np.sqrt(1+(Y*Y+z*z).sum(1)+(Y*z).sum(1)**2)
    H0=energy(pi)
    def correct(start):
        z=start.copy()
        for _ in range(7):
            H=energy(pi+z)
            res=apply(rows,z)
            res[4]=dx*x @ (H-H0)
            deriv=rows.copy()
            deriv[4]=x[:,None]*(pi+z+Y*((pi+z)*Y).sum(1)[:,None])/H[:,None]
            mat=dx*np.einsum('ijk,ljk->il',deriv,basis)
            z-=np.einsum('i,ijk->jk',np.linalg.solve(mat,res),basis)
        delta=energy(pi+z)-H0
        return float(dx*sum(delta)),max(abs(apply(rows[:4],z)).max(),abs(dx*x @ delta))
    out=[]
    gram=dx*np.einsum('ijk,ljk->il',rows,basis)
    cost_direction=mask*np.sin(7*x[:,None])*np.cross(e[0],n)
    cost_direction-=np.einsum('i,ijk->jk',np.linalg.solve(gram,apply(rows,cost_direction)),basis)
    stimulus=bump((x-3.58)/.24)[:,None]*np.cross(e[2],n)
    for lam in (1e-4,5e-5):
        val,err=correct(lam*stimulus)
        lo,hi=0.,lam
        for _ in range(16):
            if correct(hi*cost_direction)[0]>=val:
                break
            hi*=2
        for _ in range(36):
            mid=(lo+hi)/2
            val2,err2=correct(mid*cost_direction)
            if val2<val:
                lo=mid
            else:
                hi=mid
        out.append([lam,mid,val,val2,float(max(err,err2,abs(val-val2)))])
    return [float(np.linalg.eigvalsh(gram)[0]),
            float(abs(vel-a*rows[3]-U*rows[0]).max()),out]

def retest():
    solve=src['solve']
    ref=solve(.09,96,0)
    out=[]
    for amp in (.125,.0625):
        inc,outer,inner,origin,_,zero=ref-solve(.09,96,amp)
        out.append([float(t) for t in (amp,inc,outer,inner,abs(inc-outer-inner),abs(origin),abs(zero))])
    return out

def tilt():
    def R(T,X,k):
        n,y,u=jet(T,k*X+(1 if k==0 else 0))
        pi=mu*u
        g=mu*np.outer(y,[k,m.sqrt(1-k*k),0])
        C=e+g @ g.T
        H=m.sqrt(np.linalg.det(C)+pi @ C @ pi)
        w=H-a*np.cross(n,pi)[2]-b
        HY=(np.linalg.det(C)*np.linalg.inv(C)+np.outer(pi,pi)) @ g[:,0]/H
        flux=-pi @ g[:,0]+a*np.cross(n,HY)[2]
        return (w-flux/b)/(2*a*mu)
    vals=[]
    dt=1.e-5
    for k in (1.,.72,.35,0.):
        coord=k if k else 1.
        n,y,u=jet(0,coord)
        obs=(R(dt,1-dt,k)-R(-dt,1+dt,k))/(2*dt)
        g=-np.cross(u-k*y,u+k*y)[2]/2
        yy=(jet(0,coord+dt)[1]-jet(0,coord-dt)[1])/(2*dt)
        extra=-(1-k*k)*np.cross(n,yy)[2]/2
        vals.append([float(w) for w in (k,obs,g,extra,abs(obs-g-extra))])
    return vals

def compute_data():
    return dict(bound=test_gap(),sums=pair(),returns=retest(),tilt=tilt())

replay_data = compute_data
