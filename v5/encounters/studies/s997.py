from pathlib import Path
import math as m
from fractions import Fraction as Q
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(G,V,K,a,b):
    def dot(X,Y):
        return sum(i*j for i,j in zip(X,Y))
    x=1+G[0]**2-V[0]**2
    z=G[0]*G[1]-V[0]*V[1]
    y=1+G[1]**2-V[1]**2
    det=Q(x*y-z*z)
    d=Q(m.isqrt(det.numerator),m.isqrt(det.denominator))
    if d<=0 or d*d!=det or x<=0:
        raise ValueError('root')
    def mat(v):
        return ((y*v[0]-z*v[1])/d,(x*v[1]-z*v[0])/d)
    def sq(v):
        return dot(mat(v),v)
    h=d+sq(V)
    p0=-dot(G,mat(V))
    U=sq(G)
    tau=U-d
    w=h-b-a*dot(K,mat(V))
    f=p0+a*dot(G,mat(K))
    R=(x+y)/d-a*a*sq(K)-2*b
    D=[V[i]+G[i] for i in range(2)]
    for i in range(2):
        for j in range(2):
            val=int(i==j)-D[i]*D[j]+D[i]*G[j]+G[i]*D[j]
            if val!=((x,z),(z,y))[i][j]:
                raise ValueError('matrix')
    for s in (-1,1,Q(3,5)):
        r=[V[i]-a*K[i]+s*G[i] for i in range(2)]
        if 2*w-(1-s*s)*U-2*s*f!=R+sq(r) or R<0:
            raise ValueError('residual')
    if h*tau-p0*p0!=-1 or h-p0<1 or abs(tau-p0)>h-p0:
        raise ValueError('potential')
    return w-f

def step(s):
    if s<=-2:
        return 0.
    if s>=-1:
        return 1.
    y=s+2
    d=1/(1-y)-1/y
    return 1/(1+m.exp(-max(-600,min(d,600))))

def bump(t):
    return m.exp(-1/(1-t*t)) if abs(t)<1 else 0.

def quad(f,l,r,n=128):
    dx=(r-l)/n
    return m.fsum((1 if i in (0,n) else 2+2*(i%2))*f(l+dx*i) for i in range(n+1))*dx/3

a,b,c,sigma=.8,.6,.8,.5
def control(eps,sign):
    beta=1+sign*eps/8
    alpha=quad(lambda s:-s*step(s),-2,-1)+.5
    lo,hi=b-.05,b
    for _ in range(52):
        B=(lo+hi)/2
        if B+eps**2*(1-B)*alpha/(c-B)>b:
            hi=B
        else:
            lo=B
    A=m.sqrt(1-B*B)
    g0=-A/(1+B)
    def data(s):
        g=g0*step(s)
        v=A+B*g
        d=B-A*g
        return g*g/d,-g*(v-a)/d,(1-a*v)/d-b+g*(v-a)/d+g*g/d
    def I(i):
        return (quad(lambda s:-s*data(s)[i],-2,-1)+data(0)[i]/2)/(c-B)
    u=((beta-1)*sigma-eps**2*(I(1)-I(0)))/(a*eps)
    v2=sigma-eps**2*I(0)-2*g0*eps*u
    rA=(1-a*A)/B-b
    predicted=rA+eps**2*(I(2)-2*rA/(c-B))
    def J(f):
        return quad(lambda s:-s*f(s),-1,0,512)/(1+c)
    l0=lambda s:bump(8*(s+.8125))
    k1=lambda s:bump(8*(s+.5))
    k2=lambda s:bump(8*(s+.1875))
    lscale=1/J(l0)
    ratio=J(k1)/J(k2)
    k0=lambda s:k1(s)-ratio*k2(s)
    kscale=m.sqrt((v2-(u*lscale)**2*J(lambda s:l0(s)**2))/J(lambda s:k0(s)**2))
    def profile(s):
        return u*lscale*l0(s)+kscale*k0(s)
    # Direct densities on the three subregions, midpoint integration
    def direct(g,v):
        d=m.sqrt(1+(g-v)*(g+v))
        return (b-d,b-d+g*g/d,-g*(v-a)/d,d+v*(v-a)/d-b)
    def front(s):
        g=g0*step(s)
        return direct(g,A+B*g)
    def wave(s):
        g=g0+profile(s)/eps
        return direct(g,-g)
    def mid(fn,n,left):
        out=[0.]*4
        for i in range(n):
            x=left+(i+.5)/n
            v=fn(x)
            for k in range(4):
                out[k]+=-x*v[k]/n
        return out
    m1=mid(front,2048,-2)
    m2=mid(wave,1024,-1)
    back=direct(0,A)
    plateau=direct(g0,-g0)
    x=eps*eps/(c-B)
    y=eps*eps/(1+c)
    means=[(1-2*x)*back[i]+x*m1[i]+(x-y)/2*plateau[i]+y*m2[i] for i in range(4)]
    error=max(abs(means[0]),abs(means[1]-sigma),abs(means[2]-beta*sigma))
    impulse=eps*quad(lambda s:wave(s)[3],-1,0,1024)
    gap=means[3]-means[2]
    missed=eps**2*(1-b)*alpha/(c-b)
    return [beta,error,gap/eps**2,abs(gap-predicted),eps*impulse,missed,
            min(profile(-.5),profile(-.1875)),max(profile(-.5),profile(-.1875))]
def compute_data():
    Z=(0,0)
    K=(1,0)
    a0,b0=Q(4,5),Q(3,5)
    sample=[(Z,(a0,0),K),((3,0),(-3,0),K),((-4,0),(4,0),K),
            ((Q(3,4),0),(0,Q(3,5)),(b0,0)),((Q(4,3),0),(0,Q(4,5)),Z),((1,2),(-1,-2),(0,1))]
    jets=[jet(*s,a0,b0) for s in sample]
    quiet=jet((3,0),(-3,0),K,0,1)
    d={'jets':list(map(float,jets)),'quiet':[float(quiet),float(1/b0-b0)]}
    for n in (64,128,256):
        for sign,key in ((-1,'below'),(0,'edge'),(1,'above')):
            d[key+str(n)]=control(1/n,sign)
    return d

replay_data = compute_data
