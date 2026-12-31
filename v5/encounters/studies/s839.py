from pathlib import Path
from math import sqrt, prod
from fractions import Fraction as F
from itertools import product, permutations, combinations_with_replacement
import json

p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def project():
    signs=list(product((-1,1),repeat=4))
    def m(x,n):
        return prod(a**k for a,k in zip(x,n))
    def average(n):
        total=0
        for a,b,c,d in signs:
            for i,j,r in product((0,1),repeat=3):
                total+=(-1)**(3-i-j-r)*m((a*i,b*j,c*r,d*r),n)
        return total/len(signs)
    keep=[]
    for n in product(range(7),repeat=4):
        if sum(n)<=6:
            val=average(n)
            if val:
                keep.extend([sum(10**(3-i)*k for i,k in enumerate(n)),val])
    return keep+[sum(c*d for a,b,c,d in signs)/16,sum(c*c for a,b,c,d in signs)/16]


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def det(m):
    if not m:
        return 1
    return sum((-1)**i*v*det([row[:i]+row[i+1:] for row in m[1:]]) for i,v in enumerate(m[0]))


def solve(m,r):
    return [det([row[:i]+[v]+row[i+1:] for row,v in zip(m,r)])/det(m) for i in range(len(r))]


def metric(u,h):
    return [[int(i==j)*(-1 if i==0 else 1)+u[i]*u[j]+h[i]*h[j]
             for j in range(len(u))] for i in range(len(u))]


def quartic(l):
    def value(indices):
        u,h=([sum((l[i][j] for i in pair if i in indices),F(0)) for j in range(3)]
             for pair in ((0,1),(2,3)))
        def d(t):
            return -det(metric([t*k for k in u],[t*k for k in h]))-1
        four=(d(2)-4*d(1))/12
        two=d(1)-four
        return -four/2+two**2/8
    return sum((-1)**sum(s)*value([i for i in range(4) if s[i]]) for s in product((0,1),repeat=4))


def angle(z):
    x=F(1) if z==0 else F(24,25)
    v=[(0,1),(0,-1),(x,z),(-x,-z)]
    l=[(F(1),-a,-b) for a,b in v]
    unique=repeat=bad=0
    for inds in combinations_with_replacement(range(3),3):
        if len(set(inds))==1:
            continue
        for s in product((-1,1),repeat=3):
            t,a,b=(sum(l[i][j]*k for i,k in zip(inds,s)) for j in range(3))
            if t*t==a*a+b*b:
                if len(set(inds))==3:
                    unique+=1
                    target=3
                else:
                    repeat+=1
                    target=next(i for i in inds if inds.count(i)==1)
                bad+=int((-a/t,-b/t)!=v[target] or abs(t)!=1)
    q=quartic(l)
    source=q/4
    energy=(source/2)**2/2
    def balance(e):
        mat=[[1,1,1],*[list(row) for row in zip(*v[:3])]]
        out=solve(mat,[-e,-e*v[3][0],-e*v[3][1]])+[e]
        return out+[out[2]*z]+[dot(out,k) for k in zip(*v)]
    return [float(w) for w in [unique,repeat,bad,q,*balance(energy),*balance(0)]]


def trace(a):
    b=sqrt(1-a*a)
    u=[.16,.27,-.11,.34]
    h=[.13,-.1,.29,.12]
    def flux(m):
        d=sqrt(-det(m))
        return [[-d*y for y in solve(m,r)] for r in [[int(i==j) for j in range(4)] for i in range(1,4)]]
    old=flux(metric(u,h))
    lt=b/(1+a*h[0])
    shift=[-a*y/(1+a*h[0]) for y in h[1:]]
    def change(w):
        return [w[0]*lt]+[x+w[0]*s for x,s in zip(w[1:],shift)]
    actual=flux(metric(change(u),change([(h[0]+a)/b]+[y/b for y in h[1:]])))
    return [row[0]-base[0]+dot(shift,base[1:]) for row,base in zip(actual,old)]


def compute_data():
    return dict(project=project(),straight=angle(F(0)),tilt=angle(F(7,25)),
                reverse=angle(F(-7,25)),slice=trace(.6)+trace(.3),
                gap=min((40+u-20/3)-(u+20+2) for u in (16,17)))

replay_data = compute_data
