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
one=cm.exp(1j*pi/3)
def first(x,h):
    return complex(x*.5,h*m.sqrt(3)/2)
def sg(t):
    return 1 if t>0 else -1

def traces(n,k):
    d={}
    angle_err=qerr=reset=null=0.
    gap=1.
    marks=[first(x,h) for x,h in product(signs,repeat=2)]+list(signs)+[x*one for x in signs]
    for i,j in product(signs,repeat=2):
        z=complex(i,j)/m.sqrt(2)
        D=loop(n,z)
        angle_err=max(angle_err,abs(develop(D)[1]-z))
        qerr=max(qerr,norm(charge(D)))
        for v in marks:
            a=tag(k,v)
            row,out=meet(a,D)
            reset=max(reset,diff(D,row),norm(sub(out[-1],c)))
            val=out[k//2][1]
            gap=min(gap,abs(val))
            d[v,i,j]=sg(val)
            null=max(null,diff(a,meet(a,loop(n,1))[1]))
    return d,[angle_err,qerr,reset,gap,null]

def prefix(r):
    # All occurrences equiprobable. The first sign is exactly balanced.
    return [(x,x if j>=r.numerator else 1) for x in signs for j in range(r.denominator)]

def trial(T,r,t,sigma,mode):
    fa,fb=prefix(r),prefix(t)
    rows=Counter()
    residual=0
    for (x,h),(y,p),a,l,b in product(fa,fb,signs,signs,signs):
        for L,B in (product(signs,repeat=2) if mode=='split' else [(l,b)]):
            X=T[first(x,h),1,-b]
            Y=T[first(y,p),sigma*l*a,-a]
            U=T[L*one if mode=='single' else L,1,-b]
            V=T[1 if mode=='single' else B,sigma*l*a,-a]
            rows[X,Y,U,V]+=1
            if mode!='split':
                want=(h*b,p*a,l*b,sigma*l*a) if mode=='single' else (h*b,p*a,l,sigma*l*a*b)
                residual+=int(want!=(X,Y,U,V))
    n=sum(rows.values())
    gamma=Fr(sum(m.prod(z)*w for z,w in rows.items()),n)
    expected=sigma*r*t if mode!='split' else Fr(0)
    dev=max(abs(16*rows[z]-n*(1+expected*m.prod(z))) for z in product(signs,repeat=4))
    lower=max(abs(sum(w*m.prod(z[i] for i in ids) for z,w in rows.items()))
              for count in (1,2,3) for ids in combinations(range(4),count))
    return [int(residual),float(dev),int(lower),float(gamma),len(rows)]

def losses(T,w):
    pairs=prefix(w)
    disagree=[]
    agree=[]
    for i,j in product(signs,repeat=2):
        z=[(x,T[first(x,h),i,j]) for x,h in pairs]
        disagree.append(Fr(sum(u!=v for (_,u),(_,v) in product(z,repeat=2)),len(z)**2))
        agree.append(abs(Fr(sum(x*u for x,u in z),len(z))))
    return sum(disagree)/4,sum(agree)/4

def compute_data():
    small,coarse=traces(32,4)
    T,fine=traces(64,8)
    d={'coarse':coarse,'curve':fine,'margin':[margin,fine[3]-margin,sum(small[k]!=T[k] for k in T)]}
    r,t=Fr(2,3),Fr(3,4)
    for name,i,j,sig,mode in [('perfect',Fr(1),Fr(1),1,'main'),('opposite',Fr(1),Fr(1),-1,'main'),
                               ('zero',Fr(0),t,1,'main'),('partial',r,t,1,'main'),('single',r,t,-1,'single'),
                               ('split',r,t,1,'split')]:
        d[name]=trial(T,i,j,sig,mode)
    a,c=losses(T,r)
    b,f=losses(T,t)
    g=Fr(d['partial'][3])
    d['loss']=[float(v) for v in (a,b,c,f,g*g-(1-2*a)*(1-2*b),g-(1-c)*(1-f))]
    return d

replay_data = compute_data
