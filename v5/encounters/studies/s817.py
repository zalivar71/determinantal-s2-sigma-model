from fractions import Fraction as Q
import math,json
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def compute_data():
    k=math.sqrt(2/3)
    v=-1/math.sqrt(3)
    c=1-v
    l=tuple(Q(j,7) for j in (-2,3,6))
    w=tuple(float(i-Q(1,3))/k for i in l)
    R=128
    T=4096*R
    geo=dict(unit=sum(x*x for x in w),axis=sum(w),gap=R*(k-max(w)),
             spacing=R*min(w[1]-w[0],w[2]-w[1]),
             cut=(T/4)**2-(T+16*R+2)**2+(T-3)**2,
             margin=16*R-math.hypot(3*R/c,R)-3*R/c,
             Q=sum(1-v for _ in w)**2/2-sum((1-v)**2 for _ in w))
    F=.37
    h=-c*F**2/2
    grad=( -v-h,-v,-v)
    symbol=sum(x*x for x in grad)-(1+h)**2-(F*(1+h+grad[0]))**2
    # Analytic scalar model integral, not a sampled solution.
    y=2*R-k*R
    integral=(1-1/(1+y)**2)/(4*k*R)
    derivative=-integral/R-1/(2*R*(1+y)**3)
    geom=dict(geo,phase=h,symbol=symbol,scaled=-R**2*derivative,
              factor=c/(12*k*math.pi**2))
    def variance(row):
        return sum(s*s for s in row)/Q(len(row))-(sum(row)/Q(len(row)))**2
    def spectral(u,positions):
        return -math.prod(u)**2*sum(variance(row)*x*x for row,x in zip(positions,u))
    def diff(rows):
        return spectral(l,rows)-spectral((l[1],l[0],l[2]),rows)
    g=(0,)
    h=(-1,1)
    j=(2,-1,-1)
    base=diff((g,h,j))
    # Physical time derivatives at a local point.
    a,b=Q(3,5),Q(4,5)
    tau_t=(1-a*Q(7,10))/b
    tau_x=-a*Q(1,10)/b
    ratio=Q(2,7)
    raw=(ratio+tau_x)/tau_t
    exact=dict(base=base,mirror=diff((h,g,j)),even=diff((g,g,j)),
               reversed=diff((g,h,(-2,1,1))),raw=raw,corrected=tau_t*raw-tau_x)
    return dict(geometry=geom,exact={i:str(j) for i,j in exact.items()})

replay_data = compute_data
