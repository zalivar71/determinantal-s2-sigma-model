import math,json
from pathlib import Path
from fractions import Fraction as Q
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def masks():
    # 0 impossible, 1 optional, 2 forced
    return ((2,2,1),(1,2,1),(1,1,1),(2,1,1),(1,0,1),(0,1,1),(1,1,0))

def bound(s,m,n):
    d0=sum(i>0 for i,j,o in s)-m
    d2=sum(j>0 for i,j,o in s)-n
    vals=[sum(o for i,j,o in s if i>=2-u and j>=2-v)-u*d0-v*d2
          for u in (0,1) for v in (0,1)]
    return [max(0,vals[3]),max(vals)]

def compute_data():
    s=masks()
    simple=tuple((min(i,1),min(j,1),o) for i,j,o in s)
    a,b=Q(3,5),Q(4,5)
    vel,grad=Q(-2,3),Q(5,7)
    w2=(vel**2+b**2*grad**2)/(2*b**3)
    f2=-vel*grad/b
    L=5
    kin=Q(8,5)+Q(8*L**2,3)
    current=kin-Q(8,15)
    rho=.75
    rate=.05/math.hypot(1,rho)/rho/(math.hypot(1,1/rho)-math.sqrt(1-.05**2))
    t=.03
    gap=rho*(1-math.cos(rate*t))/2
    return dict(mixed=bound(s,6,3),both=bound(s,5,5),zero=bound(simple,4,4),
                w2=float(w2),f2=float(f2),kin=float(kin),current=float(current),
                gap=gap,travel=2*t/3)

replay_data = compute_data
