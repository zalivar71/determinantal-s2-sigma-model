import math,json
from pathlib import Path
p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def compute_data():
    x,y,z,t=.5,-.4,.2,.3
    u,v=.7,-.3
    k=.8
    q=k*u
    c,s=.8,.6
    area=x*t-y*z
    sx,sy=-x*u-y*v,-z*u-t*v
    h=math.sqrt(1+x*x+y*y+z*z+t*t+area**2+u*u+v*v+sx*sx+sy*sy)
    jx=(q*sx-k*x-area*k*t)/h
    jy=(q*sy-k*z+area*k*y)/h
    r=h-c*(1+sx)-s*(q+k*x)
    residual=math.hypot(jx-s*sx+c*k*x,jy-s*sy+c*k*z)
    V,M,C=3.,1.,3.
    D=math.hypot(V+M,C)
    E=lambda t:M*math.hypot(1,t)+math.hypot(V,C-t*M)
    rates=[E(C/(V+M)),M*(1+M/V)*c**3,c**3,E(0)-D]
    gamma=1/math.sqrt(17)
    # opposite local columns, q changes sign
    g,charge=.3,.7
    H=math.sqrt((1+g*g)*(1+charge**2))
    eq=[H,-g*charge,-g*H/(1+g*g),g*H/(1+g*g)]
    # two points, positive excess weights 1 and 2, free current
    moving=[2-.5*3,2-3,0.,.75]
    return dict(current=[jx,jy],square=2*h*r,residual=residual,rates=rates,
                cancel=[gamma,-gamma],eq=eq,moving=moving)

replay_data = compute_data
