from pathlib import Path
import math,json

p=Path(__file__).resolve().parents[1]
sqrt=math.sqrt


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def jet():
    # Order of the columns is azimuth, radial, axial.
    u=(.75,-.4,.15)
    v=(.25,.9,-.35)
    mom=(1.1,-.85)
    S=[-mom[0]*i-mom[1]*j for i,j in zip(u,v)]
    B=[u[i-2]*v[i-1]-v[i-2]*u[i-1] for i in range(3)]
    h=sqrt(1+dot(u,u)+dot(v,v)+dot(B,B)+dot(mom,mom)+dot(S,S))
    k=.8
    s=-.6
    c=.8
    Z=[((1+dot(v,v))*x*x+(1+dot(u,u))*y*y-2*dot(u,v)*x*y+z*z)/h
       for x,y,z in zip(u,v,S)]
    result=[]
    for sign in (-1,1):
        a,b=sign*u[0],sign*v[0]
        e1=c*h-1-sign*S[0]
        e2=mom[0]+a-s*h*k
        e3=mom[1]+b
        r=h-c-s*k*mom[0]-sign*(c*S[0]+s*k*u[0])
        squares=e1*e1+e2*e2+e3*e3+s*s*h*h*(1-k*k)+dot(B,B)
        squares+=sum(x*x for row in (u,v,S) for x in row[1:])
        product=a*e2+b*e3-sign*S[0]*e1
        result.extend([2*h*r-squares,
                       product-(a*a+b*b+S[0]**2-h*sign*(c*S[0]+s*k*u[0])),
                       2*r-Z[2],
                       2*(Z[0]+Z[1]-2*Z[2])+8.5*r-sign*(c*S[0]+s*k*u[0])])
    return result


def layers(sign):
    R=.6
    r=R/2
    contributions=[r,sign*(R*R-r*r)/R]
    return [max(abs(sum(contributions[i:])) for i in (0,1)),
            abs(1+sign),1/r+1/R]


def extension(z):
    alpha=z**-4
    beta=4*(z**-3-alpha)
    return z*(-4*z**-5+4*(-3*z**-4+4*z**-5))+3*beta


def duration(t):
    # All energies divided by the volume, t measured in radii.
    b=.8
    a=.6
    C=2*a/b
    D=sqrt(4+C*C)
    F=D-1/b-a*a/b
    c=2/D
    lam=c/(8*(F+c))
    g=1-sum([.3,.45])
    K=max(96,(9.5-g)/g)
    def rhs(d):
        scale=(16*(F+d)+196*b)/(1-a)
        return K*d+4*lam*(F+d)+4/t*sqrt(scale*d/(lam*g))
    lo,hi=0,c/K
    for _ in range(64):
        mid=(lo+hi)/2
        if rhs(mid)>c:
            hi=mid
        else:
            lo=mid
    return [hi,hi/F,c/K]


def local(k,omega):
    # Partial derivatives of (omega*k*y/(r^2*d), -omega*k*x/(r^2*d)).
    x,y=3.,4.
    rr=x*x+y*y
    d=sqrt(1-omega*omega+k*k/rr)
    def derivative(u):
        du=-k*k*u/(d*rr**2)
        return 1/(rr*d)-u*(2*u*d+rr*du)/(rr*d)**2
    curl=-omega*k*(derivative(x)+derivative(y))
    return [curl,(omega-.6)*(-k*x)/(rr*d)]


def compute_data():
    return dict(jet=jet(),layers=layers(1)+layers(-1),
                extension=[extension(1.),extension(1.5),4+3*8**2],
                duration=duration(1)+duration(100),
                local=local(.7,.6)+local(.7,.7)+local(-.7,.7))

replay_data = compute_data
