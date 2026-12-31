from pathlib import Path
import math as m
import json
import numpy as np
import sympy as sp

p=Path(__file__).resolve().parents[1]
ell=m.acos(-1/3)
eye=np.eye(3)
n,e,h=eye
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def skew(w):
    return np.cross(w,eye).T

def factors(w):
    d=np.outer(w,w)
    return {0:d,1:(eye-d-1j*skew(w))/2,-1:(eye-d+1j*skew(w))/2}

def times(poly,w,length):
    out={}
    for k,M in factors(w).items():
        for j,v in poly.items():
            l=j+k*length
            out[l]=out.get(l,0)+M @ v
    return {j:v for j,v in out.items() if np.linalg.norm(v)>1e-12}

def axis(angle):
    return np.array([0.,-m.sin(angle),m.cos(angle)])

def trial(angle,cut):
    edges=[(axis(angle+j*m.pi/3),3) for j in range(3)]
    if cut:
        edges[0]=(axis(angle),2)
        edges.append((-axis(angle),1))
    v={0:h}
    for w,l in edges:
        v=times(v,-w,l)
    value=sum(a*np.exp(1j*k*ell*.37/3) for k,a in v.items())
    degree=max(v)
    out=[]
    err=0.
    if not cut:
        while max(v)>0:
            a=v[max(v)]
            proj=np.outer(a,a.conj())/np.vdot(a,a)
            b=2*proj.imag
            w=np.array([b[2,1],b[0,2],b[1,0]])
            err=max(err,float(np.linalg.norm(w-edges[-1-len(out)][0])))
            out.append(w)
            v=times(v,w,3)
        S=eye
        for w in out[::-1]:
            S=S @ sum(M*np.exp(1j*k*ell) for k,M in factors(w).items()).real
        dist=[float(np.linalg.norm(S @ n-(m.cos(k*ell)*n-m.sin(k*ell)*e))) for k in (-1,0,1)]
        err=max(err,min(dist),float(np.linalg.norm(v[0]-h)))
        prefix=int(np.argmin(dist))-1
    else:
        prefix=0
    return [degree,len(out),prefix,err]+value.real.tolist()

def jets(word):
    d=[sp.eye(3)]+[sp.zeros(3) for _ in range(4)]
    for i,c in enumerate(word):
        for j in range(3):
            a=(-1)**i*[1,sp.Rational(1,2),-sp.Rational(1,2)][j]
            b=(-1)**i*(1 if c=='A' else -1)*(sp.sqrt(3)/2 if j else 0)
            g=sp.Matrix([[0,-a,-b],[a,0,0],[b,0,0]])
            d=[sum((sp.binomial(l,k)*d[l-k]*g**k for k in range(l+1)),sp.zeros(3)) for l in range(5)]
    return d

def compute_data():
    d={k:trial(a,c) for k,a,c in [('parallel',0,False),('other',.4,False),('split',.4,True)]}
    diff=[a-b for a,b in zip(jets('BBBAAA'),jets('BBAABA'))]
    d['matrix2']=[int(x.is_zero_matrix) for x in diff[:3]]
    d['matrix3']=[int(x) for x in diff[3]]
    d['matrix4']=[int(x/sp.sqrt(3)) for x in diff[4]]
    d['height5']=float(-diff[4][2,1]*ell**4/24)
    t,r=10000,5
    N=3*t
    d['count_gap']=t*m.log(2)-m.log(t+1)-m.log(48*N)-18*sum(m.log(2*(2*N)**j+1) for j in range(1,r+1))
    d['width']=[N*(N*ell**2*1.5/2) for N in (18,36)]
    return d

replay_data = compute_data
