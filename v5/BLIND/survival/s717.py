from pathlib import Path
import math
import json
import numpy as np
from scipy.special import ellipj
from scipy.optimize import brentq
from scipy.integrate import solve_ivp

root=Path(__file__).resolve().parents[1]
a=.6
b=.8
A=3.
d=1.
amp=.2


def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'


def norm(x):
    return float(np.max(np.abs(x)))


def clocks(j):
    T=(math.pi/2+2*math.pi*j)/a
    G=1.44
    lap=.37
    n=np.array([1.,0.,0.])
    E=np.array([0.,0.,1.])
    B=np.cross(n,E)
    def rhs(t,U):
        V=a*(-math.sin(a*t)*n+math.cos(a*t)*E)
        N=math.cos(a*t)*n+math.sin(a*t)*E
        lapN=math.sin(a*t)*(lap*B-G*E)
        return np.r_[U[3:],-a*a*U[:3]-2*(V @ U[3:])*N+b*b*(lapN-N*(N @ lapN))]
    sol=solve_ivp(rhs,(0,T),np.zeros(6),method='DOP853',rtol=2e-13,atol=2e-15)
    if not (sol.success): raise ValueError("solver condition")
    predicted=n*(b*b*T/(4*a)*G)+B*(b*b*lap/(2*a*a))
    rows=[]
    for R in (32,64,128):
        t=T*(1+b*b/(4*a*a*R*R))
        def reading(g):
            cn=ellipj(a*t,b*b*g/(a*a*R**2))[1]
            return float(cn*4*a*R**2/(b*b*T))
        rows.append(dict(R=R,levels=[reading(g) for g in (.64,1.,1.44)],cut=brentq(reading,.64,1.44)))
    return dict(j=j,vector=sol.y[:3,-1].tolist(),expected=predicted.tolist(),rows=rows)


def links(k,n):
    u=2*math.pi*np.arange(n)/n
    def point(v):
        t=k*u+v
        r=A+d*np.cos(t)
        x=np.column_stack([r*np.cos(u),r*np.sin(u),d*np.sin(t)])
        du=np.column_stack([-r*np.sin(u),r*np.cos(u),np.zeros(n)])
        dt=d*np.column_stack([-np.sin(t)*np.cos(u),-np.sin(t)*np.sin(u),np.cos(t)])
        return x,du+k*dt
    def level(x):
        r=np.hypot(x[:,0],x[:,1])-A
        psi=np.arctan2(x[:,1],x[:,0])
        t=np.arctan2(x[:,2],r)
        s=np.hypot(r,x[:,2])-d
        return math.pi/2-s*(1+amp*np.cos(t-k*psi))
    def grad2(x,h):
        return sum(((level(x+h*e)-level(x-h*e))/(2*h))**2 for e in np.eye(3))
    x,v=point(math.pi/2)
    y,w=point(3*math.pi/2)
    diff=x[:,None,:]-y
    val=np.sum(np.einsum('ijk,ijk->ij',diff,np.cross(v[:,None,:],w))/np.linalg.norm(diff,axis=2)**3)
    val*=math.pi/n**2
    errs=[]
    for t,sign in [(math.pi/2,-1),(3*math.pi/2,1)]:
        h=1e-4
        z=point(t)[0]
        dg=(grad2(point(t+h)[0],h)-grad2(point(t-h)[0],h))/(2*h)
        errs.append([norm(level(z)-math.pi/2),norm(grad2(z,h)-1),norm(dg-sign*2*amp)])
    # crossings of the disk of the inner core circle by the first curve
    t=k*(u+.17/n)+math.pi/2
    z=d*np.sin(t)
    v0=(A+d*np.cos(t)<A)
    crossing=int(np.sum(((z<0)&(np.roll(z,-1)>0)&v0).astype(int))-
                 np.sum(((z>0)&(np.roll(z,-1)<0)&v0).astype(int)))
    return dict(k=k,n=n,link=float(val),disk=crossing,error=np.max(errs,axis=0).tolist())


def compare():
    u=np.arange(128)*2*np.pi/128
    def avg(k,s):
        f=math.pi/2-s*(1+amp*np.cos(u[:,None]-k*u))
        return np.mean(np.exp(1j*f)*(A+(d+s)*np.cos(u[:,None]))*(d+s))
    cells=np.array([1,1,2,2])
    profiles=[]
    for signs in ([1,1,-1,-1],[1,-1,1,-1]):
        signs=np.array(signs)
        parts=lambda z:sorted([cells[z==i].tolist() for i in (1,-1)])
        profiles.append(dict(after=parts(signs),before=parts(-signs),
                             residual=max(abs(sum(g*avg(k,s).imag for g,k in zip(signs,cells))) for s in (-.1,.1))))
    return dict(groups=profiles,err=max(abs(avg(1,s)-avg(2,s)) for s in (-.1,.1)))


def compute():
    return dict(a=a,A=A,d=d,amp=amp,clocks=[clocks(j) for j in (-1,0,1)],
                geometry=[links(k,n) for k in (0,1,2,-2) for n in (128,256)],compare=compare())
