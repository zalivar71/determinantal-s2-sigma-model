"""Independent finite tests for packet 793. No PDE time stepping."""
from pathlib import Path
from math import sqrt
import json
import heapq
import numpy as np

p=Path(__file__).resolve().parents[1]

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def cycles(succ):
    rest=set(succ)
    out=[]
    while rest:
        a=min(rest)
        row=''
        while a in rest:
            rest.remove(a)
            row+=a
            a=succ[a]
        if not (a == row[0]): raise ValueError("numerical condition in study 793")
        out.append(row)
    return out

def reach(parts):
    out=[]
    for src in parts[0]:
        cur=set(src)
        for level in parts[1:]:
            cur=set().union(*(set(row) for row in level if set(row)&cur))
        out.append([int(bool(set(dst)&cur)) for dst in parts[-1]])
    return out

def schedule(order):
    # a -> c -> b -> a and d -> d
    perm=dict(a='c',c='b',b='a',d='d')
    lev=[cycles(perm)]
    for i,j in order:
        perm[i],perm[j]=perm[j],perm[i]
        lev.append(cycles(perm))
    edges=[((k,x),(k+1,y)) for k in range(len(lev)-1)
           for x in lev[k] for y in lev[k+1] if set(x)&set(y)]
    adj={}
    for i,j in edges:
        adj.setdefault(i,set()).add(j)
        adj.setdefault(j,set()).add(i)
    und=[]
    for x in lev[0]:
        q={(0,x)}
        for _ in range(len(adj)):
            q|=set().union(*(adj[a] for a in q))
        und.append([int((2,y) in q) for y in lev[-1]])
    return dict(order=order,levels=lev,forward=reach(lev),back=reach(lev[::-1]),both=und)

def grid(n,power):
    def point(a):
        x,y=(2*i/n-1 for i in a)
        return np.array([x*y,x,y,0.])
    adj={}
    gap=0.
    rank=None
    for i in range(n+1):
        for j in range(n+1):
            a=(i,j)
            adj[a]=[]
            for b in ((i-1,j),(i+1,j),(i,j-1),(i,j+1)):
                if min(b)<0 or max(b)>n:
                    continue
                d=point(b)-point(a)
                t,x,y,z=(point(a)+point(b))/2
                # F and its derivatives at edge midpoint
                u=x*y-t
                J=np.array([[-1.,y,x,0.],[0.,0.,0.,1.]])
                J=np.diag([power*u**(power-1),power*z**(power-1)]) @ J
                G=J.T @ J
                rank=int(np.linalg.matrix_rank(G))
                e=1.e-6
                h=float(np.linalg.norm(d))
                price=sqrt(max(0.,float(d @ G @ d)))
                noisy=sqrt(float(d @ (G+e*np.eye(4)) @ d))
                gap=max(gap,abs(price-np.linalg.norm(J @ d)),price,abs(noisy-h*sqrt(e)))
                adj[a].append((b,d[0],h,noisy))
    def dist(a,b,up,idx):
        costs={a:0.}
        q=[(0.,a)]
        while q:
            w,c=heapq.heappop(q)
            if c==b:
                return w
            if w>costs[c]:
                continue
            for edge in adj[c]:
                k,dt=edge[:2]
                if up and dt<0:
                    continue
                y=w+edge[idx]
                if y<costs.get(k,float('inf')):
                    costs[k]=y
                    heapq.heappush(q,(y,k))
        return None
    tests=[]
    for a,b,up in [((0,0),(n,n),False),((0,0),(n,n),True),((0,n),(n,n),True)]:
        tests.append([dist(a,b,up,j) for j in (2,3)])
    return dict(n=n,power=power,rank=rank,gap=float(gap),paths=tests)

def null():
    roots,weights=np.polynomial.legendre.leggauss(4)
    cov=np.array([1.,-1.,0.,0.])
    rows=[]
    for k in [3,5]:
        cost=0.
        ranks=[]
        for u,w in zip(roots/2,weights/2):
            G=np.outer(cov,cov)*(k*u**(k-1))**2
            cost+=w*sqrt(G[0,0])
        for u in [-.5,0.,.5]:
            ranks.append(int(np.linalg.matrix_rank(np.outer(cov,cov)*(k*u**(k-1))**2)))
        rows.append(dict(power=k,length=float(cost),ranks=ranks))
    return rows

a=.1
v=1/3
lam=.2
mu=.5

def measure(xyz,s):
    x,y,z=xyz
    r=float(np.linalg.norm(xyz))
    psi,dp=1.,0.
    if r>=1.:
        psi=0.
    elif r>.8:
        h=(r-.8)/.2
        w=np.exp(-1/h+1/(1-h))
        psi=1/(1+w)
        dp=-psi*(1-psi)*(1/h**2+1/(1-h)**2)/.2
    F=np.array([0.,mu*z*psi])
    R=1+F @ F/4
    N=np.r_[F,2-R]/R
    J=np.zeros((2,4))
    J[:,0]=[s*v*(1-r*r)*psi,a]
    J[1,3]=mu*psi
    if r>0:
        J[1,1:]+=mu*z*dp*np.array(xyz)/r
    D=(np.vstack([np.eye(2),-F/2])-np.outer(N,F/2))/R
    deriv=D @ J
    G=deriv.T @ deriv
    V=deriv[:,0]
    B=deriv[:,1:]
    eta=np.diag([-1.,1.,1.,1.])
    g=eta+G
    d=sqrt(-np.linalg.det(g))
    mom=d*np.linalg.solve(np.eye(3)+B @ B.T-np.outer(V,V),V)
    q=np.cross([-1.,0.,0.],N) @ mom
    w=d+V @ mom-a*q-sqrt(1-a*a)
    T=eta-d*np.linalg.inv(g)
    rec=np.r_[G.ravel(),T.ravel(),q,w]
    err=max(np.max(abs(G-J.T @ J/R**2)),abs(w-(T[0,0]-a*q+1-sqrt(1-a*a))),
            np.max(abs(T[0,1:]+B.T @ mom)))
    return rec,float(err),float(G[0,0])

def equalities():
    gap=0.
    low=1.
    for xyz in [(0,0,0),(.25,.125,-.25),(.8,0,.4),(.85,0,.34),(0,0,1.5)]:
        left,lerr,tl=measure(xyz,1)
        right,rerr,tr=measure(xyz,-1)
        gap=max(gap,lerr,rerr,float(max(abs(left-right))))
        low=min(low,tl,tr)
    return dict(gap=gap,min_rate=low,margin=mu*v-2*lam*a)

def leading(u):
    delta=lam*(2*u**2-u**4)
    T=2*delta/v
    rows=[]
    for t in (0.,T):
        z=-a*t/mu
        roots=np.roots([1.,0.,-2.,0.,(delta-v*t)/lam])
        rr=sorted(float(w.real) for w in roots if abs(w.imag)<1e-10)
        balls=[]
        for s in [1,-1]:
            if t==0:
                balls.append([])
                continue
            # roots in the velocity plateau only
            cand=np.roots([s*v*t,0.,delta-s*v*t*(1-z*z)])
            balls.append(sorted(float(w.real) for w in cand
                                 if abs(w.imag)<1.e-10 and abs(w)**2+z*z<.8**2))
        rows.append(dict(t=t,critical=v*t-delta,roots=rr,B=balls))
    b=[int(bool(c)) for c in rows[-1]['B']]
    return dict(u=u,delta=delta,rows=rows,extra=[b,b[::-1],[0,0]])

def compute():
    return dict(schedules=[schedule(['ab','cd']),schedule(['cd','ab'])],
                grids=[grid(n,k) for n in (8,16) for k in (1,3)],null=null(),
                mechanics=equalities(),jets=[leading(u) for u in (.125,.0625)])
