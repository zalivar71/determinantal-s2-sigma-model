from pathlib import Path
import math,json
p=Path(__file__).resolve().parents[1]
a,b=.6,.8


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def front(sign,s,l):
    c=sign*b
    g=(s,l)
    V=(a-c*s,-c*l)
    A=1+s*s-V[0]**2
    B=s*l-V[0]*V[1]
    C=1+l*l-V[1]**2
    d=math.sqrt(A*C-B*B)
    def lam(z):
        return ((C*z[0]-B*z[1])/d,(A*z[1]-B*z[0])/d)
    pi=lam(V)
    j=lam(g)
    w=d+dot(V,pi)-a*pi[0]-b
    S=-dot(g,pi)
    T=dot(g,j)+b-d
    v=dot(V,g)
    L=1+dot(g,g)
    xi=(-v-sign*math.sqrt(v*v+L*(1-dot(V,V))))/L
    coeff=-2*(c*L+v)
    H=1.25
    scale=d*d*H/coeff
    rate=scale-sign*a*s*scale/d
    return [d,w,-pi[1],pi[0]-a/b,S+a*j[0]-c*w,j[1]+c*pi[1],
            -j[0]-c*(pi[0]-a/b),T-c*S,xi-c,coeff,rate]


def exchange(v):
    u,r=.175,1.4
    def one(x):
        d=math.sqrt(1-v*v-x*x)
        w=2*x/r
        m=v*x*w/d
        n=w*(d+x*x/d)
        return [-m*(v-a)-n*x,n,-m,-2*(v*n-x*m)]
    plus,minus=one(u),one(-u)
    return plus+[x+y for x,y in zip(plus,minus)]


def tilt():
    # N=(cos f,0,sin f), G_nu=0, V along e2.
    f=.45
    v=.35
    d=math.sqrt(1-v*v)
    m=(-math.sin(f)*v/d,0,math.cos(f)*v/d-a/b)
    n=(math.cos(f),0,math.sin(f))
    return [-b*dot(n,m),0*dot(n,m)]


def compute_data():
    return dict(expand=front(1,.125,.25),shrink=front(-1,.125,.25),
                polar=front(1,0.,.25),tilt=tilt(),edge=exchange(a),
                plateau=exchange(.45))

replay_data = compute_data
