import math,json
from pathlib import Path
p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def compute_data():
    a,b=.6,.8
    m=a/b
    f,r,l,g,k=.2,.4,-.3,.7,.5
    jet=[b/2*(l*l+m*m*f*f+k*k)+(b**4*r*r+g*g)/(2*b),
         -b*b*(r*g+l*k), b**3*k*k+b*g*g]
    # long and transverse channels at the cone, and a transverse interior oscillation
    velo=.48
    inside=b*m*m/2/(1-(velo/b)**2)
    edge=b*l*l+b**3*r*r
    ray=[edge,b*edge,b*b*edge,inside,velo*inside,velo*velo*inside]
    price=[2*t*t/(2+t*t) for t in (1,math.sqrt(2),2)]
    width=[b*b-(.25*b)**2,b*b/3]
    z=.25
    d=b+a*z
    transit=[-a,z*z/d,b*z*z/d,z*z/(d*b)]
    q1,q2=[(1+z*z)/(b+a*y)**3 for y in (z,-z)]
    M=2*z*z*q1*q2/(q1+q2)
    # stationary discrete window, width per coordinate 2/3
    return dict(jet=jet,ray=ray,price=price,width=width,transit=transit,
                cost=M,window=[1,0,0,0,2/3,2/3,2,2/3],edge=b-.3)

replay_data = compute_data
