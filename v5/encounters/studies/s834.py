from itertools import product, permutations
from math import prod, sqrt, cos, sin, pi
from pathlib import Path
import json

p=Path(__file__).resolve().parents[1]
signs=(-1,1)
waves=((1,0,0,-1),(1,0,0,1),(1,-1,0,0),(1,1,0,0))


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def action4(s):
    # Degrees 2 and 4 of -det from the graph itself.
    u,h=([sum(s[i]*waves[i][j] for i in ids) for j in range(4)]
         for ids in ((0,1),(2,3)))
    det=[0]*5
    for perm in permutations(range(4)):
        coeff=[-(-1)**sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])]
        for i,j in enumerate(perm):
            a=(-1 if i==0 else 1)*int(i==j)
            b=u[i]*u[j]+h[i]*h[j]
            coeff=[a*x+b*y for x,y in zip(coeff+[0],[0]+coeff)]
        det=[x+y for x,y in zip(det,coeff+[0]*(5-len(coeff)))]
    return det[1]**2/8-det[2]/2


def resonance(ids):
    return sum(all(sum(c*waves[i][j] for c,i in zip(s,ids))==0
                   for j in range(4)) for s in product(signs,repeat=4))


def mean(coef,phase,index):
    # Derivative in the direction of the selected packet.
    total=0.
    for t,x,z in product(range(5),repeat=3):
        q=[(t-z)*2*pi/5+phase,(t+z)*2*pi/5,(t-x)*2*pi/5,(t+x)*2*pi/5]
        total+=coef*prod((cos if i==index else sin)(w) for i,w in enumerate(q))
    return total/125


def contrasts(powers):
    def val(i,j,l,s,r):
        return prod(x**d for x,d in zip((i,j*s,l,l*r),powers))
    def change(l,s,r):
        return sum((-1)**(i+j)*val(i,j,l,s,r) for i,j in product((0,1),repeat=2))
    def result(r):
        return sum(s*((change(1,s,r)+change(-1,s,r))/2-change(0,s,r))
                   for s in signs)/2
    return [result(1),result(-1),(result(1)-result(-1))/2]


def compute_data():
    c=sum(prod(s)*action4(s) for s in product(signs,repeat=4))/16
    a,b=.6,.8
    q,p0=.91,-.23
    h=sqrt(1+q*q+p0*p0)
    rate=(1-a*q/h)/b
    u=p0/h/rate
    v=(q/h-a)/b/rate
    d=sqrt(1-u*u-v*v)
    def cost(r):
        qs=[a/b+j*r for j in signs]
        hs=[sqrt(1+x*x) for x in qs]
        return [sum(hs)/2,sum(y-a*x-b for x,y in zip(qs,hs))]
    gap=min(min(2*t/sqrt(5)-7,12-2*t/sqrt(5),7-t/sqrt(5),
                (40+u0)/sqrt(5)-12)-1.25
            for u0 in (-10,10,11) for t in (abs(u0),))
    return dict(action=c,zero=[resonance(idx) for idx in ((0,1,2,3),(0,1,2,2),(0,1,3,3))],
                slopes=[mean(c,pi/2,i) for i in range(4)]+[mean(c,0,0),mean(c,-pi/2,0)],
                cuts=contrasts((1,1,1,1))+contrasts((1,1,2,0))+contrasts((1,1,0,0))
                     +contrasts((0,1,1,1))+contrasts((1,1,0,1)),
                boost=[u/d,v/d,1/d],delay=cost(.17)+cost(-.17),clearance=gap)

replay_data = compute_data
