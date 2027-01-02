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

from itertools import product,combinations
from collections import Counter

signs=(-1,1)
tau=.016
s=tau/2
margin=(m.sqrt(3)-1)/(2*m.sqrt(2))*s-(1+8*pi+4*tau)*s*s/2

def tag(n,v):
    arc=[(m.cos(j*tau/n),m.sin(j*tau/n)*v.real,m.sin(j*tau/n)*v.imag) for j in range(n+1)]
    return join(arc,arc[::-1])

def front(n,a):
    return join(tag(n,complex(a)),tag(n,cm.exp(-1j*pi/3)))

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

def numeric(n,k):
    traces={}
    angle_err=q_err=reset=reading=0.
    distance=1.
    for i,j in product(signs,repeat=2):
        z=complex(i,j)/m.sqrt(2)
        D=loop(n,z)
        angle_err=max(angle_err,abs(develop(D)[1]-z))
        q_err=max(q_err,norm(charge(D)))
        for a in signs:
            row,R=meet(front(k,a),D)
            reset=max(reset,diff(D,row),norm(sub(R[2*k],c)),norm(sub(R[4*k],c)))
            e1,e2=R[k//2][1],R[2*k+k//2][1]
            distance=min(distance,abs(e1),abs(e2))
            reading=max(reading,abs(e1-s*z.real*a),abs(e2-s*(z*cm.exp(-1j*pi/3)).real))
            traces[a,i,j]=(R,(m.copysign(1,e1),m.copysign(1,e2)))
    fa,fb=front(k,-1),front(k,1)
    A=join(fa,loop(n,complex(-1,1)))
    B=join(fb,loop(n,complex(-1,-1)))
    left,right=meet(A,B)
    direct=max(diff(right,traces[-1,-1,-1][0]),diff(left,traces[1,-1,1][0]))
    null=diff(meet(fa,loop(n,1))[1],fa)
    return traces,[angle_err,q_err,reset,reading,distance,direct,null]

def table(T,sigma,mode):
    rows=[]
    mismatch=0
    for a,b,P,Q in product(signs,repeat=4):
        for aa in signs if mode>0 else (a,):
            for bb in signs if mode>1 else (b,):
                X,U=T[aa,b*Q,Q][1]
                Y,V=T[bb,sigma*a*P,P][1]
                mismatch+=int((X,U,Y,V)!=(aa*b*Q,Q,bb*sigma*a*P,P))
                rows.append((X,Y,U,V,P*Q))
    return rows,mismatch

def stats(rows):
    n=len(rows)
    dev=0
    for k in (1,2,3):
        for cols in combinations(range(4),k):
            cnt=Counter(tuple(r[i] for i in cols) for r in rows)
            dev=max(dev,max(abs(cnt[w]*2**k-n) for w in product(signs,repeat=k)))
    joint=sum(x*y*u*v for x,y,u,v,_ in rows)/n
    cond=[2*sum(x*y for x,y,u,v,z in rows if z==l)/n for l in signs]
    side=max(abs(sum(r[i] for r in rows if r[4]==l)) for i in (0,1) for l in signs)
    return [len(set(r[:4] for r in rows)),dev,joint,*cond,side]

def compute_data():
    small,d0=numeric(32,4)
    T,d=numeric(64,8)
    out={'coarse':d0,'curve':d,'margin':[margin,d[-3]-margin]}
    fail=0
    for j,key in ((1,'plus'),(-1,'minus')):
        for mode,tail in enumerate(('','_one','_two')):
            rows,err=table(T,j,mode)
            fail+=err
            out[key+tail]=stats(rows)
    out['change']=[fail,max(diff(T[1,i,j][0][16:],T[-1,i,j][0][16:])
                             for i,j in product(signs,repeat=2)),
                   sum(T[key][1]!=small[key][1] for key in T)]
    return out

replay_data = compute_data
