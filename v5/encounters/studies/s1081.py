from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(a,u,g):
    b=m.sqrt(1-a*a)
    w=a*m.sqrt(1-u*u)
    c=m.sqrt(1-w*w)
    x=sum(i*i for i,j in g)
    y=sum(j*j for i,j in g)
    z=sum(i*j for i,j in g)
    det=(1+x)*(1+y)-z*z
    d=m.sqrt((c*c+x)*(1+y)-z*z)
    t=((1+y)*x+(c*c+x)*y-2*z*z)/(d*d)
    T=det/d*t
    def momentum(i,j,v):
        l,r=w-v*i,-v*j
        p1=(1+y)*l-z*r
        p2=(1+x)*r-z*l
        return -(i*p1+j*p2)/m.sqrt(det-l*p1-r*p2)
    s=1.e-5
    diff=sum((momentum(i,j,s)-momentum(i,j,-s))/(2*s) for i,j in g)
    def density(h):
        r=m.exp(-2*h)
        return m.exp(3*h)*(m.sqrt((c*c+r*x)*(1+r*y)-r*r*z*z)-b)
    dilation=(density(s)-density(-s))/(2*s)
    error=max(abs(diff-T),abs(dilation-3*(d-b)+d*t))
    lower=T-(d-c)-b*(1-c/d)
    upper=2*(d-c)/b**2-T
    return error,lower,upper

def radial(a,R,amp):
    b=m.sqrt(1-a*a)
    s=a**(-.5)
    k=m.pi/(R+s)
    M=1/R-k/m.tan(k*R)
    A=Y=U=T=L=0.
    n=2048
    for i in range(n):
        r=(i+.5)/n
        t=r*r
        f=amp*m.exp(1-1/(1-t))
        g=2*r*f/((1-t)**2*R)
        u=m.sin(f)
        c=m.sqrt(b*b+(a*u)**2)
        h=m.sqrt(1+g*g)
        A+=t*c*g*g/(1+h)
        U+=t*(a*u)**2/(b+c)
        Y+=t*g*g/(h*(1+h))
        T+=t*g*g/(c*h)
        L+=t*u*u
    v=(b*k/a)**2
    return ((2*Y+2*M*A/b-k*k*L)/(2*Y+2*M*A/b),
            T/(A+U)-min(1,2*v/(1+v))/(1+M),2/b**2-T/(A+U))

def compute_data():
    rows=[jet(a,u,[(.61,-.3),(.25,k),(-.12,.34)])
          for a in (0.,.39,.94) for u in (0.,.53,1.) for k in (-.7,1.3)]
    jets=[max(v[0] for v in rows),min(v[1] for v in rows),min(v[2] for v in rows)]
    n=4096
    f=g=0.
    for i in range(n):
        r=(i+.5)/n
        x=m.pi*r
        f+=m.sin(x)**2
        g+=(m.pi*m.cos(x)-m.sin(x)/r)**2
    ell=g/f
    def ratio(a,R):
        return 2*ell/((1-a*a)*ell+(a*R)**2)
    a=1e-5
    ball=[abs(ell-m.pi**2),ratio(a,m.pi/(2*a)),ratio(a,2*m.pi/a)]
    def test(g):
        d=m.sqrt(1-a*a+g*g)
        return (1+g*g)*(d+m.sqrt(1-a*a))/d**3
    slopes=[test(1.e-5),test(1.e6)]
    samples=[radial(v,R,amp) for v in (.04,.85) for R in (.01,3.,200.)
             for amp in (.02,1.8)]
    gaps=[min(r[i] for r in samples) for i in range(3)]
    return dict(jets=jets,ball=ball,slopes=slopes,gaps=gaps)

replay_data = compute_data
