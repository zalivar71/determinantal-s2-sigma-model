from pathlib import Path
from math import sin,cos,pi,sqrt
from itertools import product,combinations_with_replacement
import json

p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def resonances():
    # 0=A/2, 1=A, 2=B, 3=C, 4=D. Twice each frequency.
    modes=((1,0,-1),(2,0,-2),(2,0,2),(2,-2,0),(2,2,0))
    total=other=0
    for ids in combinations_with_replacement(range(5),4):
        for signs in product((-1,1),repeat=4):
            if sum(s for s,i in zip(signs,ids) if i==2)==0:
                continue
            if all(sum(s*modes[i][k] for s,i in zip(signs,ids))==0 for k in range(3)):
                total+=1
                if ids!=(1,2,3,4):
                    other+=1
    return [total,other]


def cubic(alpha):
    return sum((cos(t+alpha)+cos(2*t))**3
               for t in (2*pi*i/9 for i in range(9)))/9


def force(beta):
    acc=0.
    for i,j,k in product(range(5),repeat=3):
        t,x,z=(2*pi*l/5 for l in (i,j,k))
        acc+=6*sin(t-z+pi/2)*cos(t+z+beta)*sin(t-x)*sin(t+x)
    return acc/125


def response(sign,power):
    value=0.
    for r,s in ((3,sign),(7,sign),(10,-sign),(14,1)):
        for y,w in ((-.5,.25),(0.,.5),(.5,.25)):
            value+=s*w*((r+y)**power-(-r+y)**power)/2
    return value


def compute_data():
    gap=100
    for u in (-10,10,11):
        for vx,vz in ((1,0),(-1,0),(0,1),(0,-1)):
            for forward,t in ((True,u),(False,-40-u)):
                c=(vx+2*vz)*t/sqrt(5)*(1 if u<0 else -1)
                inside=forward and vz==-1
                gap=min(gap,(min(c-7,12-c) if inside else max(7-c,c-12))-1.25)
    return dict(cubic=[cubic(a) for a in (0,pi/4,pi/2)],modes=resonances(),
                force=[force(b) for b in (0,pi/2,pi)],gap=gap,
                layers=[response(s,k) for k in (0,1,3) for s in (1,-1)])

replay_data = compute_data
