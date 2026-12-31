from pathlib import Path
from math import hypot,sqrt,cos,sin,pi,cosh,sinh
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def cross(x,y):
    return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def jet():
    a,b=.6,.8
    t=1e-5
    h=.3*t
    r=sqrt(1-h*h)
    f=b*.2*t
    N=(r*cos(f),r*sin(f),h)
    m2,m3=-.2*t,.75+.7*t/b
    m=(-(m2*N[1]+m3*h)/N[0],m2,m3)
    Pi=cross(m,N)
    G=[]
    for u,n in zip((.3,-.4,.1),(.2,.5,-.4)):
        dr=-h*t*n/r
        G.append((dr*cos(f)-r*sin(f)*b*t*u,dr*sin(f)+r*cos(f)*b*t*u,t*n))
    B=[dot(N,cross(G[i-2],G[i-1])) for i in range(3)]
    S=[-dot(Pi,g) for g in G]
    H=sqrt(1+sum(dot(g,g) for g in G)+dot(B,B)+dot(Pi,Pi)+dot(S,S))
    return [(H-b-a*m3)/(b*t*t)]+[(s+.75*cross(N,g)[2])/(t*t) for s,g in zip(S,G)]


def profile():
    R=1.25
    V=4*pi*R**3/3
    I=V*R**2/5
    v=(.3,.4,0)
    D=(.8,-.4,1)
    s=dot(v,D)/3
    # exact quadratic moments of an affine Z and linear gradient of u
    e=(.56**2/V+dot(D,D)/I+3*s*s/I)/2
    p=[s*x/I for x in D]
    z=.75*R
    C=V*(1-3*(z*cosh(z)-sinh(z))/(z*z*sinh(z)))
    return [e-dot(v,p)]+p+[C]


def compute_data():
    D=1.5
    I=.75
    def add(p):
        r=min(1.,3*I*p/D**2)
        return p*r-(r*D)**2/(6*I)
    t=1.75
    K,E,P,O=1.1,.4,.3,1.3
    return dict(jet=jet(),profile=profile(),gain=[add(x) for x in (.4,1.,1.7)],
                shift=[K+t*P-O*E,(K-.7*E+.2*P)+(t-.2)*P-(O-.7)*E])

replay_data = compute_data
