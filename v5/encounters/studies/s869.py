from pathlib import Path
from math import sqrt,sin,cos,atan,tan,exp,fsum
import json
p=Path(__file__).resolve().parents[1]
a,b,n=.8,.6,1
R=n*b/a


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def integral(fun,l,u,N=96):
    s=(u-l)/N
    return (fun(l)+fun(u)+fsum((4 if i%2 else 2)*fun(l+i*s) for i in range(1,N)))*s/3


def read(f,ft,fx):
    c=cos(f)
    g=n/R
    D=sqrt(1+c*c*g*g)
    L=sqrt(1+fx*fx-ft*ft)
    H=D*(1+fx*fx)/L
    j=-c*c*g*L/D
    az=-a*j/(H-b)
    ur=-b*j/a
    radial=-D*ft*fx/(L*(H-b))
    loss=1-ft*ft-D*D*ur*ur
    return [H,az,ur,radial,loss]


def B(x):
    return sqrt(x*x+n*n)


def V(x):
    return ((n*n+.25)*x*x+n*n*(n*n-.5))/B(x)**4


def diff(fun,x,h):
    return (fun(x+h)-fun(x-h))/(2*h)


def local():
    f=.45
    D=sqrt(1+(cos(f)*n/R)**2)
    slope=sqrt(1/(b*D)**2-1)
    def angle(t):
        return 2*atan(exp(a*t)*tan(f/2))
    t=.2
    arc=integral(lambda s:read(angle(s),a*sin(angle(s)),0)[1]/R,0,t)
    return (read(0,0,0)+read(f,0,slope)+read(f,a*sin(f),0)+read(f,a*sin(f),.1)
            +[arc,angle(t)])


def tail():
    h=.0004
    t=4.5*h
    def mean(fun):
        def integrand(z):
            return exp(-.1/((z-2)*(3-z)))*fun(R+h*z) if 2<z<3 else 0.
        return h*integral(integrand,2,3,192)
    def full(x,s):
        return mean(lambda y:integral(V,(x+y-s)/2,(x+y+s)/2,8))/4
    def split(y):
        return (integral(lambda u:V(y-u),0,(y-R+t)/2,8)+
                integral(lambda u:V(y+u),0,(R-y+t)/2,8))
    def end(y,sign):
        return V((R+y+t)/2)+sign*V((R+y-t)/2)
    F=full(R,t)
    Ft=mean(lambda y:end(y,1))/8
    Fx=mean(lambda y:end(y,-1))/8
    dt=diff(lambda s:full(R,s),t,1e-6)
    dx=diff(lambda x:full(x,t),R,1e-6)
    y=F/sqrt(B(R))
    yt=Ft/sqrt(B(R))
    yx=Fx/sqrt(B(R))-R*y/(2*B(R)**2)
    flux=-yt*yx/b
    shift=R*(yt**2+yx**2-a*a*y*y)/(2*a*a)
    return [F,mean(split)/4,Ft,Fx,dt,dx,mean(lambda y:1.),t,y,yt,yx,flux,shift]


def compute_data():
    x=R
    h=1e-4
    dp=(B(x+h)+B(x-h)-2*B(x))/h**2
    P=x/B(x)**2
    return dict(local=local(),tail=tail(),
                weight=[V(x),n*n/B(x)**2-dp/(2*B(x))+P**2/4,P-diff(V,x,h)/V(x)])

replay_data = compute_data
