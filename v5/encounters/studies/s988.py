from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import json

p = Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d, sort_keys=True, allow_nan=False, indent=2)+'\n'

def rank(rows):
    basis = {}
    for row in rows:
        a = list(map(Q, row))
        for i in range(len(a)):
            if not a[i]:
                continue
            if i not in basis:
                basis[i] = [x/a[i] for x in a]
                break
            a = [x-a[i]*y for x,y in zip(a,basis[i])]
    return len(basis)

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def inner(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))

import math

def calculate(P,scale):
    K=[tuple(s*x for x in v) for v in P for s in (1,-1)]
    ids=range(len(K))
    def f(h):
        r=scale*inner(h,h)
        return r*r/2-r
    outside=0
    for i,j,k in product(ids,repeat=3):
        h=add(K[i],K[j])
        o=add(h,K[k^1])
        if inner(o,o)==0 and o not in K and f(h):
            outside+=1
    pairs={}
    for i,j in combinations(ids,2):
        pairs.setdefault(add(K[i],K[j]),[]).append((i,j))
    lines=[]
    for h,group in pairs.items():
        C=f(h)
        if C:
            for a,b in combinations(group,2):
                row=[(int(i in a)-int(i in b))*(-1)**i for i in ids]
                lines.append((row,C))
    return outside,lines

def scalar(e):
    currents=[]
    third=[]
    for j in range(8):
        x=j*math.pi/4
        u=e*math.cos(x)
        ux=-e*math.sin(x)
        t=u
        tx=ux
        xx=-u
        lam=(1+u*u/4)**-2
        den=1+lam*(ux*ux-t*t)
        gtt=-1-lam*t*t/den
        gtx=lam*t*ux/den
        gxx=1-lam*ux*ux/den
        gamma=-u/(2*(1+u*u/4))
        tt=-(gtt*gamma*t*t+2*gtx*(tx+gamma*t*ux)+gxx*(xx+gamma*ux*ux))/gtt
        currents.append(t*(tt-xx))
        third.append(2*math.cos(3*x)*(tt-xx))
    return [math.fsum(currents)/(8*e**4),math.fsum(third)/(8*e**3)]

def compute_data():
    q=291
    b=Q(2,q)
    s=3
    a=s*s
    c=a*b*b/2
    P=[(1,0,0,1),(1,1,0,0),(1,-1,0,0),(1,0,0,-1),
       (5+c,a*b,s,-4+c),(5+c,a*b,-s,-4+c),(a+2*c,2*a*b,0,-a+2*c),
       (1,Q(2,3),Q(2,3),Q(1,3)),(1,Q(1,3),Q(-2,3),Q(2,3))]
    P=[tuple(map(Q,r)) for r in P]
    N=[2*a-4*c,1,1+4*a*b,1,1,1,1]
    d={'geometry':[sum(inner(x,x)!=0 for x in P),
                   sum((v*q*q).denominator!=1 for x in P for v in x),
                   sum(sum(x[1:])*q*q%2!=1 for x in P),rank([(1,)+x for x in P[:7]]),
                   len({tuple(v/x[0] for v in x[1:]) for x in P[:7]})],
       'momentum':[float(sum(n*x[i] for n,x in zip(N,P))) for i in (1,2,3)]}
    physical=list(zip(*(P[i//2]+(-(-1)**i,) for i in range(14))))
    universal=physical+[[1]*14]
    B=[(-1)**i*int(i//2 in (1,2)) for i in range(14)]
    D=[(-1)**i*int(i//2 in (4,5)) for i in range(14)]
    d['independent']=[rank(physical),rank(universal)]
    def dot(r,v):
        return sum(x*y for x,y in zip(r,v))
    for label,scale in [('regular',Q(1)),('first',Q(1,2)),('second',Q(1,18))]:
        outside,lines=calculate(P[:7],scale)
        rows=[r for r,C in lines]
        d[label]=[outside,len(rows),rank(rows),
                  sum(dot(r,v)!=0 for r in rows for v in universal),
                  sum(abs(dot(r,B)) for r in rows),sum(abs(dot(r,D)) for r in rows)]
        if label=='regular':
            flow=[0.0]*7
            for r,C in lines:
                prod=math.prod(math.sqrt(N[i//2]/(2*P[i//2][0])) for i,x in enumerate(r) if x)
                rate=2*float(C)*prod*(1j**sum(r[:2])).imag
                for j in range(7):
                    flow[j]+=(r[2*j]+r[2*j+1])*rate
            d['flow']=flow
    outside,lines=calculate([P[j] for j in (0,1,7,8)],Q(1,2))
    rows=[r[4:]+[r[2]-r[3]] for r,C in lines]
    d['bridge']=[outside,len(lines),rank([r[:4] for r in rows]),rank(rows),
                 float(sum(2*C*(r[2]-r[3])*r[0] for r,C in lines if not any(r[1::2])))]
    def transform(v):
        t,x,y,z=v
        h=t+z
        low=a*(t-z)
        high=h-2*b*s*y+b*b*low
        return ((high+low)/2,-s*y+b*low,s*x,(high-low)/2)
    transformed=list(map(transform,P))
    probe=[transformed[i] for i in (0,1,7,8)]
    out2,lines2=calculate(probe,Q(1,18))
    d['second_bridge']=[sum(transformed[i]!=P[j] for i,j in enumerate((0,4,5,6))),
                        sum((v*q*q).denominator!=1 for x in probe for v in x),
                        sum(sum(x[1:])*q*q%2!=1 for x in probe),out2,
                        int(lines!=lines2)]
    d['field']=[v for j in (16,32) for v in scalar(1/j)]
    return d

replay_data = compute_data
