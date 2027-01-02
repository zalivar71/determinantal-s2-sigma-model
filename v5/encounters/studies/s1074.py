from pathlib import Path
import math as m
import json
import cmath as cm

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def add(x,y):
    return (x[0]+y[0],x[1]+y[1],x[2]+y[2])

def sub(x,y):
    return (x[0]-y[0],x[1]-y[1],x[2]-y[2])

def mul(a,x):
    return (a*x[0],a*x[1],a*x[2])

def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]

def norm(x):
    return m.sqrt(dot(x,x))

def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])

c=(1.,0.,0.)
pi=m.pi


def circle(n,r):
    h=m.sqrt(1-r*r)
    out=[c]
    for j in range(1,n):
        s,t=m.sin(2*pi*j/n),m.cos(2*pi*j/n)
        out.append((1-r*r*(1-t),r*s,h*r*(1-t)))
    return out+[c]

def flip(path):
    return [(x,-y,-v) for x,y,v in path]

def join(a,b):
    return a+b[1:]

def meet(a,b):
    row=b[:]
    top=[b[-1]]
    for x in a[1:]:
        nxt=[x]
        for j in range(1,len(row)):
            u=add(nxt[-1],row[j])
            nxt.append(sub(mul(2*dot(u,row[j-1])/dot(u,u),u),row[j-1]))
        row=nxt
        top.append(row[-1])
    return row,top

def move(x,y,v):
    return sub(v,mul(dot(v,y)/(1+dot(x,y)),add(x,y)))

def develop(path):
    e=(0.,1.,0.)
    V=0j
    for x,y in zip(path,path[1:]):
        s=norm(cross(x,y))
        V+=m.atan2(s,dot(x,y))/s*complex(dot(e,y),dot(cross(x,e),y))
        e=move(x,y,e)
    return V,complex(e[1],e[2])

def charge(path):
    v=(0.,0.,0.)
    for x,y in zip(path,path[1:]):
        v=add(v,cross(x,y))
    return v

def angle(x,y):
    return m.atan2(norm(cross(x,y)),dot(x,y))

from itertools import product
from collections import Counter

signs=(-1,1)
tau=.016
s=tau/2
margin=s/2-(1+8*pi)*s*s/2

def tag(n,v):
    arc=[(m.cos(j*tau/n),m.sin(j*tau/n)*v.real,m.sin(j*tau/n)*v.imag) for j in range(n+1)]
    return join(arc,arc[::-1])

def loop(n,zeta):
    psi=cm.phase(zeta)
    d=psi/(4*pi)
    u=m.sqrt((4-d*d)/3)
    z,w=(u-d)/2,(u+d)/2
    P,Q=(circle(n,m.sqrt(1-t*t)) for t in (z,w))
    # A final retraced arc in the opposite path cancels exactly.
    return join(join(P,flip(P)),join(Q,flip(Q))[::-1])

def diff(a,b):
    return max(norm(sub(x,y)) for x,y in zip(a,b))

from fractions import Fraction as Fr
letters=(-pi/3,0,pi/3)
cuts=(0,pi/3,2*pi/3,pi)

def traces(n):
    k=4
    err=charge_err=reset=null=cal=bad=mirror=0.
    gap=1.
    T={}
    for i,t in enumerate(letters):
        z=cm.exp(1j*t)
        D=loop(n,z)
        if i==0:
            D=[(x,y,-h) for x,y,h in loop(n,z.conjugate())]
        err=max(err,abs(develop(D)[1]-z))
        charge_err=max(charge_err,norm(charge(D)))
        for u in signs:
            row=D
            obs=[]
            for a in cuts+((pi/2,) if i!=1 else ()):
                v=u*cm.exp(1j*a)
                A=tag(k,v)
                row,O=meet(A,row)
                reset=max(reset,diff(D,row),norm(sub(c,O[-1])))
                if i==1:
                    null=max(null,diff(A,O))
                w=complex(*O[k//2][1:])
                cal=max(cal,abs(v.conjugate()*w/s-z))
                if a==0:
                    w0=w
                    if i==0:
                        T['mirror',u]=O
                    elif i==2:
                        mirror=max(mirror,max(abs(x[1]-y[1]) for x,y in zip(T['mirror',u],O)))
                r=(cm.exp(1j*a)*w0).real
                gap=min(gap,abs(w.real),abs(r))
                b=1 if w.real>0 else -1
                bad+=int(b*r<=0 or b*(z*v).real<=0)
                obs.append(b)
            T[i,u]=obs
    return T,[err,charge_err,reset,null,cal,mirror,gap,bad]

def observe(T,M):
    L=range(3)
    J=range(4)
    joint=Counter()
    pairs=Counter()
    total=sum(map(sum,M))
    for i,j,u,v in product(L,L,signs,signs):
        f=Fr(M[i][j],4*total)
        x,y=T[i,u],T[j,v]
        for a,b in product(J,J):
            pairs[a,b,x[a],y[b]]+=f
            joint[a,b]+=f*(x[0]!=x[a])*(y[0]!=y[b])
    flat=max(abs(pairs[a,b,u,v]-Fr(1,4)) for a,b,u,v in product(J,J,signs,signs))
    def tail(i,j):
        return joint[3-i,3-j]
    record=[tail(i,j)-tail(i+1,j)-tail(i,j+1)+tail(i+1,j+1)
            for i,j in product(L,L)]
    mismatch=max(abs(x*total-y) for x,y in zip(record,sum(M,[])))
    cov=max(abs(tail(i,j)-tail(i,0)*tail(0,j)) for i,j in product(L,L))
    return [float(flat),float(mismatch),float(cov)]+[int(x*total) for x in record]

def control(T):
    bad=0
    for i,u in product(range(3),signs):
        x=T[i,u]
        ds=[int(v!=x[0]) for v in x[:4]]
        bad+=int(ds!=sorted(ds) or x[0]!=u or ds[0]!=0 or ds[-1]!=1)
    def change(i,u,v):
        return int(T[i,u][0]!=T[i,v][-1])
    def cov(data):
        n=len(data)
        return sum(x*y for x,y in data)/n-sum(x for x,y in data)*sum(y for x,y in data)/n**2
    both=[(change(i,u,u),change(i,v,v)) for i,u,v in product((0,2),signs,signs)]
    fresh=[(change(i,u,w),change(i,v,r)) for i,u,v,w,r in product((0,2),signs,signs,signs,signs)]
    sep=[(change(i,u,u),change(j,u,u)) for i,j,u in product((0,2),(0,2),signs)]
    same=sum(T[0,u][0]*T[2,u][0] for u in signs)/2
    return [bad,change(0,1,1),change(2,1,1),cov(both),cov(fresh),cov(sep),same]

def compute_data():
    _,a=traces(24)
    T,b=traces(96)
    M=[[3,1,0],[1,1,3],[0,2,1]]
    P=[[sum(row)*sum(col) for col in zip(*M)] for row in M]
    return dict(coarse=a,curve=b,linked=observe(T,M),split=observe(T,P),
                controls=control(T),margin=[margin,b[6]-margin])

replay_data = compute_data
