from pathlib import Path
import math,json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def sample(l,r):
    a,b=.6,.8
    jac=1-l*l*r*r
    ut,uz=(1-r*r)/jac,-(1+r*r)/jac
    vt,vz=(1-l*l)/jac,(1+l*l)/jac
    t,z=l*ut+r*vt,l*uz+r*vz
    aa,ab,bb=1-a*a,-a*b*t,1+z*z-(b*t)**2
    d=math.sqrt(aa*bb-ab*ab)
    q=(bb*a-ab*b*t)/d
    m=(aa*b*t-ab*a)/d
    flux=-z*(aa/d)*b*t
    w=d+b*t*m-b
    return [q,m,aa*z/(d*b),d/b,(t-z)/(1+d/b),(t+z)/(1+d/b),
            w/b,flux/b**2,-l*l*uz,r*r*vz,-ut/uz,-vt/vz,
            -l*l*uz+r*r*vz,l*l*ut-r*r*vt]


def integrate(f,lo=-1.,hi=1.):
    def simpson(n):
        h=(hi-lo)/n
        return h/3*math.fsum((1 if j in (0,n) else 4 if j%2 else 2)*f(lo+j*h)
                             for j in range(n+1))
    return (16*simpson(512)-simpson(256))/15


def trace():
    def f(x): return (1-x*x)**2/4
    def g(x): return x**3-x
    def delay(x): return x**3/3-2*x**5/5+x**7/7+8/105
    def mid(x):
        t=2*g(x)/(1+g(x)**2)
        return -t/math.sqrt(1-t*t)*(1-g(x)**2)
    def jm(x): return 2*g(x)/(1+g(x)**2)
    return [integrate(lambda x:f(x)*(1+g(x)**2)),
            integrate(lambda x:-(2+x+delay(x))*g(x)),
            integrate(mid,0.,1.),
            integrate(lambda x:jm(x)*(1+g(x)**2),-1.,0.),
            integrate(lambda x:2*g(x),-1.,0.),
            integrate(lambda x:jm(x)**2*(1+g(x)**2)),
            integrate(lambda x:4*g(x)**2)]


def signs():
    # Normalized C1 after the passage from initial C1 and plane transfer.
    def out(r,l):
        if not r or not l:
            return -l,-r
        j=r-l
        return -r+j,-l-j
    rows=[(r,l,*out(r,l)) for r in (-1,1) for l in (-1,1)]
    return [v for r,l,x,y in rows for v in (x,y)]+[
        sum(r*l*x for r,l,x,y in rows),
        sum(r*l*y for r,l,x,y in rows),
        max(abs(x-out(r,0)[0]-out(0,l)[0])+abs(y-out(r,0)[1]-out(0,l)[1])
            for r,l,x,y in rows)]


def compute_data():
    return dict(cross=sample(-1/3,1/4),even=sample(.25,.25),
                odd=sample(-.25,.25),trace=trace(),signs=signs())

replay_data = compute_data
