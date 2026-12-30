"""Finite algebra tests for 794. No PDE integration or identification of nodes with a continuum."""
from pathlib import Path
from itertools import product
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
a=.5
b=np.sqrt(1-a*a)
q0=a/b
I=np.eye(2)
e=np.eye(3)
nodes=np.array(list(product([-.125,0.,.125],repeat=3)))

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def patch(name,pt,delta=1.):
    x,y,z=pt
    phi=x
    th=y+z*z
    dp=e[0]
    dt=e[1]+2*z*e[2]
    if name=='vary':
        phi=x+delta*x*x
        dp=(1+2*delta*x)*e[0]
    if name=='free':
        th+=x*x
        dt=dt+2*x*e[0]
    if name=='turn':
        phi=np.arctan2(y,x)
        th=z
        dp=np.array([-y,x,0.])/(x*x+y*y)
        dt=e[2]
    c,s=np.cos(th),np.sin(th)
    d,f=np.cos(phi),np.sin(phi)
    frame=np.array([[-f,d,0.],[-s*d,-s*f,c]])
    N=np.array([c*d,c*f,s])
    G=np.stack([c*dp,dt])
    K=frame @ np.cross(e[2],N)
    C=I+G @ G.T
    vals,U=np.linalg.eigh(C)
    root=(U*np.sqrt(vals)) @ U.T
    inv=np.linalg.inv(root)
    A=np.vstack([-G.T,np.cross(N,frame).T,np.cross(pt,-G).T])
    return dict(G=G,C=C,K=K,A=A,root=root,inv=inv,k=inv @ K,D=inv @ G)

def read(d,y):
    C,G,K=d['C'],d['G'],d['K']
    m2=np.linalg.det(C)
    r=d['root'] @ y
    h=np.sqrt(m2+r @ r)
    v=C @ y/h
    T=C-np.outer(v,v)
    det=np.sqrt(np.linalg.det(T))
    L=det*np.linalg.inv(T)
    R=a*G.T @ L @ K
    q=K @ y
    direct=-G.T @ y
    J=((h-a*q)*direct+a*m2*G.T @ np.linalg.solve(C,K))/h
    u=r/np.linalg.norm(r) if np.linalg.norm(r)>0 else I[0]
    D,k=d['D'],d['k']
    z=a*(D.T @ u)*(u @ k)
    J2=h*z+(a*m2/h)*D.T @ (I-np.outer(u,u)) @ k
    err=max(abs(h-(det+v @ y)),np.max(abs(R-J2)),np.max(abs(J-direct-R)),
            np.max(abs(L @ v-y)))
    return h-a*q-b,R,h,float(err)

def rank_checks():
    rows=[]
    for name in ['forbid','vary','free','turn']:
        ds=[patch(name,x+e[0] if name=='turn' else x) for x in nodes]
        M=np.hstack([d['A'] for d in ds])
        ranks=[]
        missing=[]
        for n in (6,9):
            A=M[:n]
            tgt=np.eye(n)[5]
            ranks.append(int(np.linalg.matrix_rank(A,tol=1.e-10)))
            missing.append(float(np.linalg.norm(tgt-A @ np.linalg.lstsq(A,tgt,rcond=None)[0])))
        rows.append(dict(name=name,ranks=ranks,missing=missing,
                         translation=float(max(abs(M[0]+M[5]))),
                         rotation=float(max(abs(M[8]+M[5])))))
    return rows

def equal():
    ds=[patch('free',x) for x in nodes]
    A=np.hstack([d['A'] for d in ds])
    right=A.T @ np.linalg.inv(A @ A.T)
    proj=np.eye(A.shape[1])-right @ A
    null=next(x/np.linalg.norm(x) for x in proj.T if np.linalg.norm(x)>.01)
    def obs(vec):
        vals=[read(d,y) for d,y in zip(ds,vec.reshape(-1,2))]
        return sum(t[0] for t in vals),sum(t[1] for t in vals),sum(t[2]-1/b for t in vals),max(t[3] for t in vals)
    start=[right @ (np.eye(9)[5]*(q0*len(ds)+s*.25)) for s in (1,-1)]
    W=1+max(obs(vec)[0] for vec in start)
    def price(v):
        return sum(np.sqrt(np.linalg.det(d['C'])+y @ d['C'] @ y)-a*y @ d['K']-b
                   for d,y in zip(ds,v.reshape(-1,2)))
    out=[]
    for vec in start:
        lo,hi=0.,1.
        while price(vec+hi*null)<W:
            hi*=2
        for _ in range(60):
            mid=(lo+hi)/2
            if price(vec+mid*null)<W:
                lo=mid
            else:
                hi=mid
        y=vec+hi*null
        sums=A @ y-np.eye(9)[5]*q0*len(ds)
        w,R,E,gap=obs(y)
        out.append(dict(sums=sums.tolist(),W=float(w),E=float(E),speed=(R/w).tolist(),err=gap))
    return dict(W=float(W),rows=out)

def slow():
    rows=[]
    for delta in [1.,.5,.25,.125]:
        ds=[patch('vary',pt,delta) for pt in nodes]
        defect=max(np.linalg.norm(d['k']-d['D'] @ e[0]) for d in ds)
        ranges=[]
        err=0.
        for d in ds:
            for n in e:
                l=d['D'] @ n
                k=d['k']
                vals=np.linalg.eigvalsh(a/2*(np.outer(l,k)+np.outer(k,l)))
                theory=a/2*(l @ k+np.array([-1,1])*np.linalg.norm(k)*np.linalg.norm(l))
                err=max(err,max(abs(vals-theory)))
                if n[0]==1:
                    ranges.append(vals[0])
        rows.append(dict(delta=delta,defect=float(defect),min_x=float(min(ranges)),err=float(err)))
    return rows

def bound():
    d=patch('free',np.zeros(3))
    rows=[]
    for t in (1.,10.,100.,1000.):
        y=d['inv'] @ (t*I[0])
        r=d['root'] @ y
        h=np.sqrt(np.linalg.det(d['C'])+r @ r)
        def ratio(q):
            return a*d['D'].T @ (np.linalg.det(d['C'])*I+np.outer(q,q)) @ d['k']/h**2
        R=ratio(r)
        # Recession term alone and the size of the two weights in (9).
        rows.append(dict(t=t,ratio=R.tolist(),even=float(max(abs(R-ratio(-r)))),
                         first=float(t*t/h**2),rest=float(np.linalg.det(d['C'])/h**2)))
    return rows

def mix():
    r=.125
    samples=[(sg*r*e[0],-sg*r) for sg in (-1,1)]
    samples += [(sg*r*e[2],s*r) for sg in (-1,1) for s in (-1,1)]
    samples += [(sg*r*n,0.) for n in e for sg in (-1,1)]
    def columns(shift):
        cols=[]
        for i,(pt,s) in enumerate(samples):
            x=pt+(i+1)*shift*e[1]
            d=patch('free',x)
            u=d['root'] @ np.array([s,1.])
            u/=np.linalg.norm(u)
            z=a*(d['D'].T @ u)*(d['k'] @ u)
            cols.append(np.r_[1,x,z])
        return np.array(cols).T
    H=columns(0.)
    left=H[4,:2].mean()
    right=H[4,2:6].mean()
    f=right/(right-left)
    weights=np.repeat([f/4,(1-f)/8,1/12],[2,4,6])
    results=[]
    for shift in (0.,1.e-5):
        M=columns(shift)
        target=np.eye(7)[0]
        w=weights.copy()
        if shift:
            w+=np.linalg.lstsq(M,target-M @ w,rcond=None)[0]
        results.append(dict(shift=shift,weights=w.tolist(),gap=float(max(abs(M @ w-target))),
                            rank=int(np.linalg.matrix_rank(M)),control=int(np.linalg.matrix_rank(M[:,6:]))))
    return results

def compute():
    return dict(ranks=rank_checks(),equal=equal(),slow=slow(),bound=bound(),mix=mix())
