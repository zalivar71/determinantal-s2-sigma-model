import json
from pathlib import Path
from itertools import permutations, product
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,sort_keys=True,allow_nan=False,indent=2,default=float)+'\n'

def local():
    # Coefficients through s^2 of det(I+sA), directly by permutations.
    eta=np.diag([-1.,1.,1.,1.])
    def lag(x,y,X,Y,c):
        B=np.outer(X,X)+np.outer(Y,Y)+c*(np.outer(X,Y)+np.outer(Y,X))
        q=x*X+y*Y+c*(x*Y+y*X)
        A=eta @ B
        D=eta @ np.outer(q,q)
        d=np.zeros(3)
        for t in permutations(range(4)):
            sign=(-1)**sum(t[i]>t[j] for i in range(4) for j in range(i+1,4))
            r=np.array([1.])
            for i,j in enumerate(t):
                r=np.convolve(r,[int(i==j),A[i,j],D[i,j]])[:3]
            d+=sign*r
        return d[1]**2/8-d[2]/2
    checks=[]
    for i in range(1,6):
        x,y=i/6,(i-3)/4
        X=np.sin(np.arange(4)+i)
        Y=np.cos(np.arange(4)*2+2*i)
        U,V,A=X @ eta @ X,Y @ eta @ Y,X @ eta @ Y
        c0=.5*A*A-.25*U*V-x*y*A
        c2=.5*(U*V-x*x*V-y*y*U-2*x*y*A)
        c1=.5*A*(U+V)-(x*x+y*y)*A-x*y*(U+V)
        def mix(c):
            return lag(x,y,X,Y,c)-lag(x,0,X,Y*0,c)-lag(0,y,X*0,Y,c)
        checks.append([max(abs(mix(c)-c0-c1*c-c2*c*c) for c in (-1,-.4,0,.4,1)),
                       abs(.5*(mix(-1)+mix(1))-mix(0)-c2)])
    odd=list(range(-9,10,2))
    minnorm=min((a+b)**2+(a-b)**2 for a in odd
                for v in product(odd,repeat=3) for b in [sum(v)])
    return dict(det=checks,gap=minnorm)

def nodes(n):
    x,w=roots_legendre(n)
    return x/2,w/2

def jets(x,m=1):
    h=np.maximum(1-4*x*x,1.e-12)
    f=np.exp(4*m-4*m/h)
    a=-32*m*x/h**2
    b=-32*m*(1+12*x*x)/h**3
    c=-1536*m*x*(1+4*x*x)/h**4
    return [f,f*a,f*(a*a+b),f*(a**3+3*a*b+c)]

def jdata(x,n):
    r,w=nodes(n)
    y=np.r_[r-.5,r+.5]
    wy=np.tile(w,2)
    B=(jets(y[:,None]+r)[0]**2*jets(y[:,None]+2*r)[0]).T
    X=x[:,None]
    u,v,l=jets(X),jets(X-r),jets(X+r)
    b=u[0]*v[0]*l[0]
    db=u[1]*v[0]*l[0]+u[0]*v[1]*l[0]+u[0]*v[0]*l[1]
    ddb=(u[2]*v[0]*l[0]+u[0]*v[2]*l[0]+u[0]*v[0]*l[2]+2*(
        u[1]*v[1]*l[0]+u[1]*v[0]*l[1]+u[0]*v[1]*l[1]))
    f,g,h=[.75*((m*w) @ B) for m in (b,db,ddb)]
    return [(f*f) @ wy,2*(f*g) @ wy,2*(g*g+f*h) @ wy]

def row(d,r,t):
    a,b,c=r
    x,y,z=t
    return dict(d=d,I1=a*x/4,det=(c*x+2*b*y+a*z)/64,sphere=(b*x+a*y)/32)

def samples(n,ds,fft=False):
    if fft:
        x=np.arange(n)*4/n-2
        w=np.full(n,4/n)
        ik=2j*np.pi*np.fft.fftfreq(n,4/n)
        def spec(f):
            v=np.fft.fft(f)
            return [np.fft.ifft(v*ik**j).real for j in range(4)]
        j=spec(jdata(x,120)[0])[:3]
        q=spec(jets(x,6)[0])
    else:
        x,w=nodes(n)
        j=jdata(x,n)
        q=jets(x,6)
    r=[w @ (f*f) for f in j]
    def at(d):
        if fft:
            shifted=[np.fft.ifft(np.fft.fft(f)*np.exp(-d*ik)).real for f in q[:3]]
        else:
            shifted=jets(x-d,6)[:3]
        return row(d,r,[w @ (f*g) for f,g in zip(shifted,q[1:])])
    return dict(n=n,fft=fft,work=.5*(w @ j[0])*(w @ q[0]),r=r,rows=[at(d) for d in ds])

def compute():
    ds=[.12,-.12,.02,-.02,0.,1.2]
    sweep=samples(120,[i/100 for i in range(1,51)])['rows']
    opp=[r for r in sweep if r['det']*r['sphere']<0]
    if opp:
        win=max(opp,key=lambda r:min(abs(r['det']),abs(r['sphere'])))
        ds.append(win['d'])
    return dict(local=local(),sweep=sweep,
                samples=[samples(n,ds) for n in (48,80,120)]+[samples(n,ds,True) for n in (512,1024)])
