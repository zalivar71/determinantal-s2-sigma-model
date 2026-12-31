from math import sqrt,hypot
from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jet(P,Q):
    # tangent axes e2, e3 at e1
    G=((.8,.4),(-.3,.7),(.2,-.1))
    X=sum(u*u for u,v in G)
    Y=sum(v*v for u,v in G)
    Z=sum(u*v for u,v in G)
    det=(1+X)*(1+Y)-Z**2
    H=sqrt(det+(1+X)*P*P+2*Z*P*Q+(1+Y)*Q*Q)
    s=((1+X)*P+Z*Q)/H
    t=(Z*P+(1+Y)*Q)/H
    d=det/H
    A=(1+Y-t*t)/d
    B=(s*t-Z)/d
    C=(1+X-s*s)/d
    U=A*X+2*B*Z+C*Y
    return [H,d,U,P*s-A*X-B*Z,P*t-A*Z-B*Y,Q*s-B*X-C*Z,Q*t-B*Z-C*Y,
            1-.8/H-.6*P/H, H-.8-.6*P, P*s+Q*t-U]

def compute_data():
    a=.6
    g=a-a*(1-a)/8
    f=a*(1-a)/(8*(1+g)+4*a)
    L=1e5
    H=hypot(1,L)
    w=H-.8-a*L
    return dict(jet=jet(.5,-.4),strong=jet(31.,-19.),
                moment=[a-a*1,1-a*a,0],threshold=[g,f,4*(1-(g-(1+g)*f)/a)+2*f],
                peak=[w/L,(H-1/.8)/w],gap=[(2+.03)/(1+a)-.05])

replay_data = compute_data
