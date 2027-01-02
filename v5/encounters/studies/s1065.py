from pathlib import Path
import math as m
import cmath as cm
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

a=.6
d=.5
v=d/m.hypot(1,d)
u=.14
ks=(.32,d*d/.32)
ms=(.46,.74)
dt=1.7

def root(v,k):
    return m.sqrt((1-v)/(1+v))*cm.exp(1j*m.acos(k))

def A(x,y):
    return ((x-y)/(x+y))**2

def K(x):
    return .5*(x+1/x)

def pair(x):
    return (x,x.conjugate())

def mult(x,P):
    return m.prod(A(x,y) for y in P)

Q=[root(u,k) for k in ms]
h=m.sqrt(1-u*u)
lam=[K(q).real for q in Q]
nodes=[cm.exp(1j*h*m.sqrt(1-x*x)*dt*j) for x in ms for j in (1,-1)]
inv=np.linalg.inv(np.array([[z**i for z in nodes] for i in range(4)]))
def measure(c):
    return cm.log(c[1]).real/lam[1]-cm.log(c[0]).real/lam[0]

def opposite(q):
    return 1/q

def scanner(k,D,phase=0.,empty=False):
    # Logarithms of z at T=X=0. Unwrapped phases allowed.
    P=[] if empty else list(pair(root(v,k)))
    T=2*D/(v-u)
    x0=4*T
    c0=[cm.exp(1j*x) for x in (.7,-.4)]
    c1=[c/mult(q,P) for q,c in zip(Q,c0)]
    R=P+list(pair(Q[0]))+list(pair(Q[1]))
    M=list(map(opposite,R))
    points=R+M
    desired=[] if empty else list(pair(-K(P[0])*x0+1j*phase))
    for q,c in zip(Q,c1):
        desired+=pair(-K(q)*(x0+D)+cm.log(c))
    logs=[l-cm.log(mult(q,M)) for q,l in zip(R,desired)]
    logs+= [-l-cm.log(mult(q,[r for r in points if r!=q])) for l,q in zip(logs,R)]
    # Precompute subset coefficients of the complete map.
    ids=range(len(points))
    entries=[]
    for mask in range(1<<len(points)):
        I=[j for j in ids if (mask>>j)&1]
        alpha=1j**len(I)*m.prod(A(points[i],points[j]) for i in I for j in I if i<j)
        entries.append((mask,alpha,sum(1/K(points[i]) for i in I)))
    def field(t,x):
        Z=[l+K(q)*x+.5*(q-1/q)*t for q,l in zip(points,logs)]
        mask=sum(1<<j for j,z in enumerate(Z) if z.real>0)
        E=[cm.exp(-z if z.real>0 else z) for z in Z]
        sub=[1+0j]
        for z in E:
            sub.extend([s*z for s in sub])
        tau=der=0j
        for i,C,U in entries:
            c=C*sub[i^mask]
            tau+=c
            der+=c*U
        obs=2*der/tau
        return obs.imag,obs.real
    def certificate(t,L):
        # Normalize by full mirror monomial, only after the overtake.
        X=x0+D+u*t-L
        big=((1<<len(M))-1)<<len(R)
        _,C0,U0=entries[big]
        ex=[l+K(q)*X+.5*(q-1/q)*t for q,l in zip(points,logs)]
        mask=((1<<4)-1)<<(len(R)-4)
        sums=[0.,0.,0.]
        ds=[0.,0.,0.]
        for i,C,U in entries:
            if i==big:
                continue
            j=i^big
            order=j.bit_count() if (j&mask)==j else 3
            slot=min(order,3)-1
            r=sum(z.real*(-1 if (big>>l)&1 else 1) for l,z in enumerate(ex) if (j>>l)&1)
            mag=abs(C/C0)*m.exp(r)
            sums[slot]+=mag
            ds[slot]+=abs(U-U0)*mag
        total=sum(sums)
        if total>=1:
            raise ValueError('tail')
        return 2*(ds[2]+sum(sums[1:])*ds[0]+total*(ds[1]+sums[0]*ds[0]))/(1-total)
    def read(t,L,bound=False):
        z=[]
        for i in range(4):
            t1=t+i*dt
            z.append(field(t1,x0+D+u*t1-L)[0])
        est=inv @ np.array(z)
        mag=[.5*abs(K(q))*m.exp(lam[i]*L)*abs(est[2*i]) for i,q in enumerate(Q)]
        if bound:
            noise=1e-10
            limit=noise+max(certificate(t+i*dt,L) for i in range(4))
            E=[.5*abs(K(q))*m.exp(lam[i]*L)*float(np.linalg.norm(inv,np.inf))*limit for i,q in enumerate(Q)]
            return sum(-m.log1p(-e/f)/l for e,f,l in zip(E,mag,lam))
        return measure(mag)
    def isolated(t,y):
        Z=[]
        for q,c in zip(Q,c1):
            Z+=pair(c*cm.exp(K(q)*y+1j*h*m.sqrt(1-(q.real/abs(q))**2)*t))
        tau=der=0j
        for i in range(16):
            val=(1j**i.bit_count())*m.prod(Z[j] for j in range(4) if (i>>j)&1)
            I=[j for j in range(4) if (i>>j)&1]
            V=R[-4:]
            val*=m.prod(A(V[j],V[l]) for j in I for l in I if j<l)
            tau+=val
            der+=val*sum(1/K(V[j]) for j in I)
        return (2*der/tau).imag
    def mismatch():
        return max(abs(field(T,x0+D+u*T+y)[0]-isolated(T,y)) for y in (-4.,0.,3.))
    def parity():
        return max(abs(field(0,x)[0]-field(0,-x)[0]) for x in (x0-1,x0,x0+D))
    def work():
        edge=field(0,x0+D/2)[1]
        return a*(edge-field(0,x0-D/2)[1]),a*(field(0,x0+1.5*D)[1]-edge)
    return T,c1,read,mismatch,parity,work

def series(k):
    z=m.sqrt((1-v)*(1+u)/((1+v)*(1-u)))
    L=[-8*sum(z**i*m.cos(i*m.acos(k))*m.cos(i*m.acos(x))/i for i in range(1,151,2)) for x in ms]
    return L[0]/lam[0]-L[1]/lam[1]

def compute_data():
    out={}
    work=[]
    shift=[]
    err=[]
    for n,k in enumerate(ks):
        T,c,read,mis,parity,price=scanner(k,120.)
        W=4*a*m.sqrt(1+d*d)*k/(k*k+d*d)
        W0,V0=price()
        work.extend([W,abs(W-W0),abs(V0-4*a*sum((1/K(q)).real for q in Q))])
        B=measure(c)
        shift.append(B)
        near=scanner(k,14.)
        err.extend([abs(B-series(k)),parity(),near[3](),mis()])
        L=(10.,16.,22.)
        out['bound'+str(n)]=[read(T,22.,True),abs(read(T+1.6,20.)-B)]
        out['read'+str(n)]=[read(T,y) for y in L]+[abs(read(0,L[-1])),
                    abs(scanner(k,120.,1.1)[2](T,L[-1])-B)]
    out['shift']=shift
    out['work']=work
    out['checks']=err
    out['speed']=[v,*[-(.5*(q-1/q)).real/K(q).real for q in (root(v,x) for x in ks)]]
    t,_,rd,*_=scanner(ks[0],120.,empty=True)
    out['empty']=[abs(rd(t,22.)-rd(0,22.))]
    # Extra receiver: compute complete ratios from the two orderings.
    raw=[];clean=[]
    probe=list(pair(Q[0]))+list(pair(Q[1]))
    for k in ks:
        source=list(pair(root(v,k)))
        end=list(pair(root(.07,.92)))
        M=list(map(opposite,source+probe+end))
        z=end[0]
        ratio=mult(z,M)/mult(z,M+source+probe)
        direct=mult(z,M)/mult(z,M+source)
        raw.append(ratio)
        clean.append(ratio/direct)
    out['next']=[abs(raw[0]-raw[1]),abs(clean[0]-clean[1])/abs(clean[0]),
                 max(abs(x*mult(z,probe)-1) for x in clean)]
    return out

replay_data = compute_data
