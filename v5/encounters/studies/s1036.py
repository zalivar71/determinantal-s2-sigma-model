from pathlib import Path
import math as m
import json
import numpy as np
p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(a,f,v,G):
    b=m.sqrt(1-a*a)
    K=np.array([m.cos(f),0.])
    V=np.array(v)
    G=np.array(G)
    A=np.column_stack([V,G])
    g=np.diag([-1.,1.,1.,1.])+A.T @ A
    d=m.sqrt(-np.linalg.det(g))
    pi=-d*A @ np.linalg.inv(g)[:,0]
    h=d+pi @ V
    w=h-a*K @ pi-b
    Z=G[:,2]
    S=-Z @ pi
    r=w-b*S-a*K @ Z
    cap=abs(f)<.25
    df=Z[0]/K[0] if cap else 0.
    l=b*(S+(a/b)*df)-w
    err=abs(l+r+a*(K @ Z-df))
    slack=r-a*a*m.sin(f)**2*h/2
    ext=cap and 2*np.linalg.norm(Z)<=.7*a*h*m.cos(f)
    return [float(w),float(r),float(err),float(slack),bool(ext),float(-l-.3*r)]

def wall(speed):
    # local equatorial jet, with a smooth compact extension beyond this interval
    a=.6
    b=m.sqrt(1-a*a)
    mu=a/b
    def initial(z):
        return .25*np.cos(1.3*z),mu+.36*np.sin(1.9*z+.2)
    def deriv(G,p):
        d=np.sqrt((1+G*G)/(1+p*p))
        return p*d,G/d
    def read(G,p):
        d=np.sqrt((1+G*G)/(1+p*p))
        w=(1+G*G)/d-a*p-b
        l=b*(mu-p)*G-w
        j=b*(G*G/d+b-d)-a*(p*d-a)+G*(p*d-a)/d
        return l,j
    y,v=np.polynomial.legendre.leggauss(28)
    eps=1.e-5
    def integral(t):
        z=.45*y+.2+t*speed
        G,p0=initial(z)
        plus=deriv(*initial(z+eps))
        minus=deriv(*initial(z-eps))
        Gt,pt=[(i-j)/(2*eps) for i,j in zip(plus,minus)]
        return .45*(v @ read(G+t*Gt,p0+t*pt)[0])
    l,j=read(*initial(np.array([-.25,.65])))
    predicted=j[0]-j[1]-speed*(l[0]-l[1])
    direct=(integral(eps)-integral(-eps))/(2*eps)
    return [float(z) for z in [speed,direct,abs(direct-predicted),abs(direct-j[0]+j[1])]]

def compute_data():
    jets=[jet(.6,0,[.6,0],np.zeros((2,3))),
          jet(.6,.15,[.55,.1],[[.04,.05,.02],[.2,.3,-.05]]),
          jet(.6,m.pi/2,[.3,.25],[[1.,.3,.4],[-.2,0.,.1]]),
          jet(.31,.8,[-.5,.4],[[.3,.4,.7],[.1,.4,-.3]])]
    # Check finite packing independently by exhaustive integer enumeration.
    pack=[]
    for cap,count in [(3,8),(5,13),(7,15)]:
        def score(t):
            return (t/10)**3
        vals=[score(i)+score(j)+score(k)+score(count-i-j-k)
              for i in range(cap+1) for j in range(cap+1) for k in range(cap+1)
              if 0<=count-i-j-k<=cap]
        q,r=divmod(count,cap)
        pack.append([cap,count,max(vals),abs(max(vals)-q*score(cap)-score(r))])
    # Exact angular bookkeeping on the limiting free exit.
    angles=[]
    for a in (.31,.6,.83):
        b=m.sqrt(1-a*a)
        n=np.array([1.,-.3,-1.])
        B2=np.array([.6,.2,.1])
        W=sum(b*B2)
        P=n @ B2
        loss=sum(b*B2*(1-n))
        angles.append([float(x) for x in [a,loss,abs(b*P-W+loss)]])
    return dict(jet=jets,wall=[wall(s) for s in [0.,-.25,.51]],pack=pack,angle=angles)

replay_data = compute_data
