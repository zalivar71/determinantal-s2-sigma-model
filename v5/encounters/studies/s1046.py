from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
F=2*m.pi/3
G=m.pi-F
ell=.04
k=4

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def bump(x):
    return m.exp(1-1/(1-x*x)) if abs(x)<1 else 0.

def budgets():
    records=[]
    n=1000
    for offset,slope in [(0,0),(m.pi,0),(.1,.3)]:
        W,P,Q1,Q2=0.,0.,0.,0.
        for inner,amp,width in [(True,F,1.),(False,G,ell)]:
            for scale in [1,k]:
                for j in range(n):
                    z=(2*j+1)/n-1
                    a=amp*bump(z)
                    if scale>1:
                        a=-m.asin(m.sin(a)/scale)
                    if inner:
                        v=m.tan(a/2)
                        nx=-v
                        theta=0.
                        jac=(1+m.cos(a))/2
                    else:
                        v=m.tan(a)
                        nx=0.
                        theta=offset+slope*z
                        jac=m.cos(a)
                    momentum=-nx*v
                    h=m.sqrt(1+v*v+nx*nx+momentum*momentum)
                    dx=jac*width*scale*2/n
                    W+=(h-1)*dx
                    P+=momentum*dx
                    Q1+=v*m.cos(theta)*dx
                    Q2+=v*m.sin(theta)*dx
        records.append([W,P,Q1,Q2])
    return records[0][:2]+[max(abs(r[j]-records[0][j]) for r in records for j in (0,1)),
                            max(m.hypot(*r[2:]) for r in records)]

def slopes():
    err=0.
    for i in range(1,21):
        a=G*i/20
        for j in range(1,20):
            b=F*j/20
            J=(m.cos(a)+m.cos(b))/2
            for angle in [0,.45,1.3,m.pi]:
                direct=m.hypot(m.sin(a)*m.cos(angle)-m.sin(b),m.sin(a)*m.sin(angle))/(2*J)
                folded=m.hypot(m.tan((a-b)/2),m.sqrt(m.sin(a)*m.sin(b))*m.sin(angle/2)/J)
                err=max(err,abs(direct-folded))
    def grad(g,sign):
        return abs((sign*m.sin(g)-m.sin(F))/(m.cos(g)+m.cos(F)))
    gap=.001
    out=[err,grad(G-gap,1),grad(G-gap,-1),abs(grad(G-gap,-1)-1/m.tan(gap/2)),
         grad(0,1),m.hypot(1,m.tan(F/2))**-1/2+m.cos(G)/2]
    for tau in [ell/100,ell/200]:
        g=G*bump(-2*tau/ell)
        out.extend([grad(g,1),tau*tau*grad(g,-1)])
    return out

def integral(z):
    return np.vstack((np.zeros((1,z.shape[1])),np.cumsum((z[1:]+z[:-1])*.5,axis=0)))

def angles(n):
    x=np.arange(n+1)/n
    b=np.array([bump(t-1) for t in x])
    u=np.sin(G*b)/2
    v=np.sin(F*b)/2
    # In the outer triangle row i integrate the inner variable from j to i.
    # Reverse the horizontal coordinate by subtracting prefixes.
    delta=x[:,None]-x[None,:]
    rows=np.arange(n+1)
    def solve(offset,slope):
        ext=slope*np.maximum(delta,0)
        core=(offset+slope*(x[:,None]-1))+np.zeros_like(delta)
        for _ in range(10):
            prefix=integral((np.sin(ext)*u[None,:]).T).T*(ell/n)
            outer=prefix[rows,rows,None]-prefix
            outer[delta<0]=0.
            prim=integral(u[:,None]*outer)*(ell/n)
            ext=np.where(delta>=0,slope*delta-prim+prim[rows,rows][None,:],0.)
            full=outer[:,0,None]+integral((np.sin(core)*v[None,:]).T).T/n
            core=offset+slope*(x[:,None]-1)-integral(u[:,None]*full)*(ell/n)
        return float(core[-1,-1]),float(slope/ell-u[-1]*full[-1,-1])
    c=ell*(1+ell)/4
    left,dl=solve(-2*c,.3)
    right,dr=solve(2*c,.3)
    return [solve(0,0)[0],solve(.01,0)[0],left,right,dl,dr]

def compute_data():
    lo,hi=angles(40),angles(80)
    return dict(budgets=budgets(),slopes=slopes(),sphere=hi+[max(abs(a-b) for a,b in zip(lo,hi))])

replay_data = compute_data
