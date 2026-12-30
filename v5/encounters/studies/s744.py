from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre,expit
from scipy.optimize import brentq

root=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

def step(u):
    v=np.clip(u,1.e-14,1-1.e-14)
    return expit(1/(1-v)-1/v)

def sample(n,nu):
    z,g=roots_legendre(n)
    def quad(fn,l,r):
        return (r-l)/2*(g @ fn((r+l)/2+(r-l)/2*z))
    def integ(fn,cuts):
        return sum(quad(fn,l,r) for l,r in zip(cuts,cuts[1:]))
    def m(v): return np.exp(1-1/(1-v*v))
    norm=quad(lambda u:m(2*u),-.5,.5)
    def J(a,j=0):
        v=8-abs(a)
        def integrand(u):
            x=v-u
            if j==0: b=(np.maximum(x+4,0)**2-2*np.maximum(x,0)**2+np.maximum(x-4,0)**2)/32
            if j==1: b=-np.sign(a)*np.maximum(4-np.abs(x),0)/16
            if j==2: b=np.where(np.abs(x)<4,-np.sign(x)/16,0.)
            return m(2*u)*b
        return .4*integ(integrand,[-.5]+[t for t in (v-4,v,v+4) if -.5<t<.5]+[.5])/norm
    def grid(cuts):
        return [np.concatenate(v) for v in zip(*[((r+l)/2+(r-l)/2*z,(r-l)/2*g)
                                               for l,r in zip(cuts,cuts[1:])])]
    cuts=[3.5,4.5,7.5,8.5,11.5,12.5]
    x,gx=grid([-t for t in reversed(cuts)]+[0]+cuts)
    y=np.array([J(t) for t in x])
    dy=np.array([J(t,1) for t in x])
    M=gx @ y
    EJ=gx @ (dy**2)
    a=brentq(lambda v:J(v)-.15-J(v,1)**2/4,-12.5,-3.5)
    r=J(a,1)/2
    death=dict(t=(r-a)/2-10,r=r,level=1.25-r*r-.4+J(a),dx=2*r-J(a,1),
               xx=-2+J(a,2),dt=-2*J(a,1))
    off=nu**2-quad(lambda u:2*u*step(u/nu),0,nu)
    s=brentq(lambda v:1.65-(64*v)**2+64*v*v-off-1,.001,.02)
    w=brentq(lambda v:128*v*v-2*off-1,.05,.11)
    Bp=128*w
    # Differences on the two disjoint ramps, after integrating one coordinate.
    A1=(gx @ (y*(20+w+x)))/4
    A2=(gx @ (y*(40+w-x)))/4
    # First integral with lower bound v. For second integrate along u on a separate half grid.
    passage=[]
    for sign in (-1,1):
        right=gx @ (dy**2*(Bp-sign*dy))
        left=0.
        for side in (-1,1):
            left+=integ(lambda pts:np.array([J(side*v,1)**2*(128*w-sign*J(side*v,1))
                                              for v in pts]),cuts)
        passage.append([right,left])
    def da(x):
        v=1.25-x*x
        t=np.clip(5*v,1e-14,1-1.e-14)
        q=step(5*v)
        return -2*x*(q+5*v*q*(1-q)*(1/t**2+1/(1-t)**2))
    EA=2*integ(lambda v:da(v)**2,[0,math.sqrt(1.05),math.sqrt(1.25)])
    EB=16*integ(lambda v:(2*v*step(v/nu)*(1-step((v*v-off-1.8)/.4)))**2,
                [0,nu,math.sqrt(1.8+off),math.sqrt(2.2+off)])
    def T(v,j):
        if v<=.025: return v**j
        return .025**j+quad(lambda u:j*u**(j-1)*(1-step(40*u-1)),.025,min(v,.05))
    u,gu=grid([0,.025,.05,1])
    weight=2*gu*m(u)**2
    h2=np.array([T(v,2) for v in u])
    h4=np.array([T(v,4) for v in u])
    k=1+1.5*h2[:,None]+h2[None,:]+55*h4[:,None]/24
    budget=weight @ (EA+2*EB+2*EJ*k**2) @ weight
    def test(d):
        # Seven point stencils applied to the integrated signed response.
        nodes=np.arange(-3,4,dtype=float)
        mat=nodes[None,:]**np.arange(7)[:,None]
        C=[np.linalg.solve(mat,np.eye(7)[j]*math.factorial(j))/d**j for j in range(5)]
        Y,Z=np.meshgrid(nodes*d,nodes*d,indexing='ij')
        W=m(Y)*m(Z)*np.exp(1j*Z)
        def read(params):
            total,l,q,b=params
            K=1+((total-q)*Y**2+q*Z**2)/2+b*Y**4/24
            U=W*K*(A1-A2+M*l*Y**2/4)*4/M
            def lap(F,i,j): return C[i+2] @ F @ C[j]+C[i] @ F @ C[j+2]
            return np.array([lap(W*K*2,0,0).real,lap(U,0,0).real,lap(U,0,1).imag,
                             lap(U,2,0).real,lap(U,0,2).real])
        v=np.array([5.,0.,2.,55.])
        A=np.stack([(read(v+t)-read(v-t))/.5 for t in .25*np.eye(4)],axis=1)
        return dict(h=d,jac=A.tolist(),det=np.linalg.det(A[:4]),zero=read(v).tolist(),
                    broken=read(v+np.array([0.,0.,0.,1.])).tolist())
    return dict(n=n,nu=nu,price=budget,EA=EA,EB=EB,M=M,EJ=EJ,death=death,first=[-64*s,s],
                last=[40+w,w],tails=[A1,A2],passage=passage,
                tests=[test(d) for d in (.008,.006,.004)])
def compute():
    return [sample(n,nu) for nu in (.001,.0005) for n in (32,64,96)]
