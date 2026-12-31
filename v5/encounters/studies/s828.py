import math,json
from pathlib import Path
p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def compute_data():
    a,b=.6,.8
    x,y,z,t=.5,-.4,.2,.3
    u,v=.7,-.3
    k,n=.8,.6
    area=x*t-y*z
    sx,sy=-x*u-y*v,-z*u-t*v
    h=math.sqrt(1+x*x+y*y+z*z+t*t+area**2+u*u+v*v+sx*sx+sy*sy)
    det=(1+x*x+y*y+z*z+t*t+area**2)/h
    mixed=(z*(u+x-a*h*k)+t*(v+y)+sy*(1+sx-b*h))/h
    velx=(u-x*sx-z*sy)/h
    pressure=b*(det-b)+a*(k*velx-a)+a*a*n*n
    source=2*a*n*((u+x-a*h*k)*y-(v+y)*x+sy*area)/h
    rho,height=1.2,.3
    speed=.6
    div=2*speed**3*height**2/(rho**2+speed**2*height**2)**1.5
    return dict(mixed=mixed,pressure=pressure,source=source,div=div,
                tangent=[0.,0.,0.],capture=1/(1+1/math.sqrt(2)),
                split=[.5,1/3],scale=[8.,8.,16.])

replay_data = compute_data
