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
    b,a=.8,.6
    area=x*t-y*z
    sx,sy=-x*u-y*v,-z*u-t*v
    h=math.sqrt(1+x*x+y*y+z*z+t*t+area**2+u*u+v*v+sx*sx+sy*sy)
    jx=(q*sx-k*x-area*k*t)/h
    jy=(q*sy-k*z+area*k*y)/h
    w=h-b-a*q
    r=w-b*sx-a*k*x
    ratio=math.hypot(jx-a*sx+b*k*x,jy-a*sy+b*k*z)/math.sqrt(w*r)
    def trace(R,c):
        mean=c-.5*R**2-1/24
        return [-2*R**2*mean,2*R**2*(mean+R**2/4)]
    cylinder=[v for R,c in ((.5,.3),(.75,.3),(.75,.5)) for v in trace(R,c)]
    boxes=[8*X*Z*(Z**2-X**2)/3 for X,Z in ((1,2),(3,2))]
    g=.75
    L=1/(b*math.sqrt(1+g*g))
    flux=(-a/b+a*L)*g-.05*(math.sqrt(1+g*g)-1)/b
    return dict(ratio=ratio,cylinder=cylinder,boxes=boxes,derivative=-64,
                flux=flux,balance=-a*(.2+.4)-b*(-.3))

replay_data = compute_data
