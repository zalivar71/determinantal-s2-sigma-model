from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def deriv(v,k,j):
    c=k*k/4
    term=c**j/m.factorial(j)
    val=term
    for i in range(1,28):
        term*=c*v/(i*(i+j))
        val+=term
    return val

def circle(v,k,j):
    total=[]
    r=m.sqrt(v)
    for i in range(48):
        u=k*m.cos(2*m.pi*i/48)
        term=[1.,u/(2*r),(u*u/r**2-u/r**3)/4,
              (u**3/r**3-3*u*u/r**4+3*u/r**5)/8][j]
        total.append(m.exp(u*r)*term)
    return m.fsum(total)/48

def bump(x):
    return m.exp(1-1/(1-x*x)) if abs(x)<1 else 0.

def grid(n):
    return [(2*i+1)/n-1 for i in range(n)]

a=.46
b=m.sqrt(1-a*a)
mu=a/b
D=1.2
T=3.6
rho=.44
r=.38
def sources(n):
    for i in grid(n):
        for j in grid(n):
            ti=T-D-rho*(i+j)/2
            xi=rho*(j-i)/2
            weight=mu/b*bump(i)*bump(j)*(1+.3*j)*2*rho*rho/n**2
            yield ti,xi,weight

def read(x,k,n):
    z=zx=zt=0.
    for t,xi,w in sources(n):
        X=x-xi
        v=t*t-X*X
        d1,d2=deriv(v,k,1),deriv(v,k,2)
        z+=w*2*t*d1
        zx-=w*4*t*X*d2
        zt+=w*(2*d1+4*t*t*d2)
    return z,zx,zt

def response(sign,k,n):
    pairs=[]
    for i in grid(n):
        u=r*i
        _,zx,zt=read(sign*D+u,k,n)
        pairs.append((u*bump(i)*zt,bump(i)*zx))
    return [2*r*m.fsum(v)/n for v in zip(*pairs)]

def compute_data():
    errors=[max(abs(deriv(v,k,j)-circle(v,k,j)) for k in (0.,mu,2*mu)
                for v in (.23,1.8,5.1)) for j in range(4)]
    marks=[x for s in (-1,1) for x in response(s,mu,20)]
    coarse=[x for s in (-1,1) for x in response(s,mu,14)]
    # Independent constitutive check on longitude jets with a common slope and signed correction.
    def flux(c,s):
        eta=1e-3
        _,zx,zt=read(D,mu,16)
        def one(j):
            dx=b*eta**2*zx*j
            dt=b*b*(-c*s*eta+j*eta**2*zt)
            return -dx*dt/m.sqrt(1+dx*dx-(a+dt)**2)
        return (one(1)-one(-1))/(2*eta**3*b*b*zx)
    checks=[max(abs(x/y-1) for x,y in zip(coarse,marks)),
            max(abs(x) for x in read(D,0.,20)),
            abs(flux(0.,1.)),abs(flux(1.,1.)-1),
            abs(flux(-1.,1.)+1),abs(flux(1.,-1.)+1)]
    return dict(errors=errors,marks=marks,checks=checks)

replay_data = compute_data
