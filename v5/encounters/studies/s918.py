"""Exact rational sufficient chain for a straight centre. No floating inputs."""
from fractions import Fraction as Q


def rational(x):
    if type(x) not in (int, str, Q):
        raise TypeError("use integers, Fraction or exact rational strings")
    return Q(x)


def safe(R, v, r, s, gap):
    """Two genuine hits, strict smaller radii. All inputs are Fractions."""
    hi,lo = max(r,s),min(r,s)
    A,B = R*R-hi*hi,R*R-lo*lo
    if hi>v*R and (hi-v*R)**2*B > (lo+v*R)**2*A:
        # The unconstrained minimum would require |h|>R.
        return gap*(1-v*v) <= (R-hi)*(1+v)+(R-lo)*(1-v)
    # 2(r+s)gap+(1-v^2)gap^2 <= (sqrt(A)+sqrt(B))^2.
    x = 2*(r+s)*gap+(1-v*v)*gap*gap-A-B
    return x<=0 or x*x<=4*A*B


def chain(T, W, R, v, readings):
    """Return guaranteed mass, a paying chain (input indices), exactness certified."""
    T,W,R,v = map(rational,(T,W,R,v))
    if T<0 or min(R,W)<=0 or not 0<=v<=1:
        raise ValueError("invalid interval, mass, radius or speed")
    data = sorted((*map(rational,row),i) for i,row in enumerate(readings))
    for t,r,m,i in data:
        if not (0<=t<=T and 0<r<R and 0<=m<=W):
            raise ValueError("invalid reading")
    exact = all(abs(y[1]-x[1]) <= (1-v)*(y[0]-x[0])
                for x,y in zip(data,data[1:]))
    cost = {}
    prev = {}
    ends = []
    for j,(t,r,m,_) in enumerate(data):
        links = [(Q(0),-1)] if r+(1+v)*t<=R else []
        for i in range(j):
            s,l,_,_index = data[i]
            if i in cost and safe(R,v,l,r,t-s):
                links.append((cost[i],i))
        if links:
            best,prev[j] = min(links)
            cost[j] = best+W-m
            if r+(1+v)*(T-t)<=R:
                ends.append((cost[j],j))
    if not ends:
        return Q(0),[],exact
    price,j = min(ends)
    path = []
    while j>=0:
        path.append(data[j][3])
        j = prev[j]
    return max(Q(0),W-price),path[::-1],exact

from pathlib import Path
from fractions import Fraction as Q
import json


p = Path(__file__).resolve().parents[1]


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False)+'\n'


def compute_data():
    d={}
    e=[2,6,4,5,7,3,6,3,4,5,1]
    result=[]
    for start in (0,5):
        val,path,exact=chain(5,50,2,1,[(i,1,50-e[start+i]) for i in range(6)])
        if not exact:
            raise ValueError('common radius')
        result.append((50-int(val),[i+start for i in path]))
    d['turn']=[50-result[0][0]-result[1][0]+e[5]]+result[0][1]+result[1][1][1:]
    d['variable']=[int(safe(Q(1),v,Q(4,5),Q(1,5),Q(91,100)))
                   for v in (Q(0),Q(1,3),Q(1,2),Q(1))]
    d['critical']=[int(safe(Q(1),Q(1),Q(1,2),Q(1,2),q))
                   for q in (Q(3,2),Q(3,2)+Q(1,10**18))]
    # Missing endpoints, strict variation of radius, (1) holds.
    m,path,flag=chain(4,20,2,'1/2',[('1/2','1',18),(2,'3/4',17),('7/2','1',19)])
    d['partial']=[int(m),int(flag)]+path
    T=Q(3,2)+Q(1,10**8)
    s=T/2
    d['pairs']=[float((Q(1,2)+s)**2-1-s*s),
                float((Q(79,100)+s-Q(1,2))**2-1-(s-Q(1,2))**2),
                float(Q(79,100)-1/T)]
    upper,lower=Q(7501,10000),Q(12498,10000)
    d['triple']=[float(T*(T-Q(3,2))/4),
                 float(((upper-Q(1,2))**2-(lower-1)**2)/lower),
                 float(Q(5,4)-(upper+Q(1,10000))/lower)]
    d['mass']=[max(0,20-sum(prices)) for prices in ((2,3,1),(8,9,7))]
    # Three observations at 0,1,4, insertion at 2.
    # Positions on a line, multipliers of either sign.
    x=[.5,1.,2.]
    y=1.5
    a=[.75,-.25,.5]
    d['sum']=[sum(w*(y-u) for w,u in zip(a,x)),
              sum(w*u+abs(w)*.2 for w,u in zip(a,x))+abs(a[0])+abs(a[0]+a[1])+2*abs(a[2])]
    b,c,T,r0=.25,.8,4.,.05
    d['field']=[r0+b*T/2,c*T/2-r0]
    return d



replay_data = compute_data
