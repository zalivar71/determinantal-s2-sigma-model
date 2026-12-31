from pathlib import Path
import math as m
p=Path(__file__).resolve().parents[1]
import json

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def compute_data():
    a,b=.6,.8
    out={}
    def w(x):return m.hypot(1,x)-a*x-b
    X,Y=-.25,1.5
    out['mix']=[w(t*X+(1-t)*Y)+w((1-t)*X+t*Y) for t in (0.,.3,.5,1.)]
    G=.75
    M=m.hypot(1,G)
    z=-.2
    q=(a+z)/m.sqrt(M*M-(a+z)**2)
    out['dual']=[q,M*m.hypot(1,q)-a*q-b,z*(q-a/b)+m.sqrt(M*M-(a+z)**2)-b+a*z/b]
    out['thin']=[]
    for Q in (.5,-.5):
        for d in (.02,.002,.0002):
            V1=4*m.pi*d*(1+d+d*d/3)
            V2=4*m.pi*d*(1+3*d+7*d*d/3)
            U=Q+a/b*(V1+V2)
            out['thin'].append(V1*m.hypot(1,.4/d)+V2*m.hypot(1,U/V2)-a*U-b*(V1+V2))
    def k(r):
        x=(a/b)**2*(16-r*r)
        y=sum((-x/4)**j/(m.factorial(j)*m.factorial(j+1)) for j in range(18))
        return -(a/b)**2*y/(8*m.pi)
    # Pairs of equal integration weights for the zero mean controls.
    rows=[]
    for goal,r in zip((1.,-3.,4.),(.5,1.5,2.5)):
        amp=goal/(k(r)-k(r+.3))
        rows.append((amp,k(r),k(r+.3)))
    out['cuts']=[]
    out['costs']=[]
    for cut in (1,2):
        for i,j in ((1,1),(1,-1),(-1,1),(-1,-1)):
            val=cost=0.
            for l,(amp,u,v) in enumerate(rows):
                x=amp*(i if l<cut else j)
                val+=x*u-x*v
                cost+=2*(m.hypot(1,b*.001*x)-1)/b
            out['cuts'].append(val)
            out['costs'].append(cost)
    ks=[-2.,1.,2.,3.]
    out['budget']=[]
    for sign in (-1,1):
        B=[.5+sign*2*(k-1)/m.sqrt(14) for k in ks]
        W=sum((m.hypot(1,b*.3*x)-1)/b for x in B)
        out['budget'].extend([sum(B),sum(x*x for x in B),sum(x*k for x,k in zip(B,ks)),W])
    out['front']=[]
    for s in (.125,.03125,.0078125):
        L=1.5
        R=.25
        def integral(f):
            return sum(f(-1+(i+.5)/512) for i in range(1024))/512
        B=lambda x:(1-x*x)/m.sqrt(s)
        r=lambda x:L+s*x
        out['front'].extend([L*B(0),4*m.pi*s*integral(lambda x:r(x)**2*B(x)**2),
                             3*s/(4*R**3)*integral(lambda x:r(x)*(R**2-(s*x)**2)*B(x))])
    return out

replay_data = compute_data
