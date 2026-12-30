import json
from pathlib import Path
from itertools import product
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,sort_keys=True,allow_nan=False,indent=2,default=float)+'\n'

def bump(v):
    t=1-v*v
    z=np.exp(1-1/t)
    return z,-2*v*z/t**2

def layers(n,u):
    v,w=roots_legendre(n)
    h=.01
    f,fp=bump(v)
    norm=w @ (f*f)
    m=f*f/norm
    dm=2*f*fp/(norm*h)
    weight=w[:,None]*w[None,:]/8
    cm=m[:,None]*m
    dx=dm[:,None]*m
    dz=m[:,None]*dm
    mom=np.zeros(6)
    direct=0.
    records=np.zeros((3,2))
    margx={}
    margz={}
    for i,j,k in product([-1.,1.],repeat=3):
        x=i+h*v[:,None]
        z=j*np.sqrt(1+k*u)+h*v
        moment=cm*weight
        for a,b in enumerate([1.,x,z,x*x,z*z,x*z]):
            mom[a]+=np.sum(moment*b)
        G=-z*z+z**6/5+x*x*(-1+z**4)
        direct-=np.sum(moment*G)
        Bz=x*(-z+z**5/5)
        for a,sign in enumerate([1.,0.,-1.]):
            for b,s in enumerate([3.,7.]):
                obs=-.5*s*sign*(dx*z+dz*x)
                records[a,b]-=np.sum(weight*obs*Bz)
                if a==0 and b==1:
                    margx[i]=margx.get(i,0)+obs @ w/8
                    margz[j,k]=margz.get((j,k),0)+w @ obs/8
    zero=max(float(np.max(np.abs(v))) for v in [*margx.values(),*margz.values()])
    kicks=[records[:,0]+(L-3)/4*(records[:,1]-records[:,0]) for L in (12,16)]
    return dict(u=u,mom=mom.tolist(),poly=direct,records=records.tolist(),
                kicks=[a.tolist() for a in kicks],marginal=zero)

def jet(n):
    r,w=roots_legendre(n)
    f,fr=bump(r)
    norm=np.sqrt(.5*(w @ (f*f)))
    f,fr=f/norm,fr/norm
    x,z=.25,.4
    A=20+x*z
    P=1+x-2*z+x*x+.5*z*z
    Gdot=z*(1+2*x)+x*(-2+z)
    c,cr=P*f,P*fr
    lap=3*f
    # Longitudinal integral of D/A from -1 to 1.
    t=-1+(r[:,None]+1)*(1+r)/2
    primitive=(bump(t)[0]**2 @ w)*(r+1)/(4*norm**2)
    result=[]
    for s in (3.,7.):
        g=-lap*(s+48+r)/4
        # First integrate D_s(g-c_r) on [-1,1], then the Laplacian term up to s.
        inner=-lap*(r[:,None]+48+r)/4
        w1=A*(.5*w*f*f) @ (inner-cr)
        w2=-.25*(A*lap+2*Gdot*f)*(w @ primitive+s-1)
        vals=[]
        for shift in (0.,.29):
            a=np.arange(16)[:,None]*np.pi/8+shift
            p0=c*np.cos(a)
            p1=(cr-g)*np.sin(a)
            q0=A*c*np.sin(a)
            q1=(w1+w2-A*cr)*np.cos(a)
            vals.append([2*np.mean(p0*q0,axis=0) @ w,
                         2*np.mean(p0*q1+p1*q0,axis=0) @ w])
        result.append(dict(s=s,phase=vals,flux=-s*P*Gdot))
    return result

def compute():
    return [dict(n=n,layers=[layers(n,u) for u in (.25,.85)],jet=jet(n)) for n in (64,112,176)]
