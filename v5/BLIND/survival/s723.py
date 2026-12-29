import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq

root=Path(__file__).resolve().parents[1]
cuts=[-.8,-.5,-.2]


def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'


def bump(z):
    h=np.maximum(1-4*z*z,1.e-30)
    f=np.exp(4-4/h)
    l=-32*z/h**2
    return np.array([f,l*f,(l*l-32/h**2-512*z*z/h**3)*f])


def Q(f,g,r):
    # Differentiate (f(t-r)+g(t+r))/r before contracting in t,r.
    y=(f[0]+g[0])/r
    a=(f[1]+g[1])/r
    b=(g[1]-f[1]-y)/r
    aa=(f[2]+g[2])/r
    ab=(g[2]-f[2]-a)/r
    bb=aa-2*b/r
    return -r*(a*a*aa-2*a*b*ab+b*b*bb)


def form(f,r):
    return (f[1]**2-2*f[0]**2/r**2)/r**4


def quadrature(n):
    z,w=roots_legendre(n)
    z,w=z/2,w/2
    a=bump(z[:,None])
    b=bump(z[None,:])
    zero=np.zeros_like(a)
    r=(4.5+z[None,:]+1.5-z[:,None])/2
    area=w[:,None]*w[None,:]
    rows=[]
    for i,j in [(1,1),(1,-1),(-1,1),(-1,-1),(0,1),(1,0)]:
        f,g=i*a,j*b
        kernel=-.5*np.sum(area*(f[0]*form(g,r)+g[0]*form(f,r)))
        direct=.25*np.sum(area*(Q(f,g,r)-Q(f,zero,r)-Q(zero,g,r)))
        out=[]
        for u in cuts:
            r2=(6.75+z-u)/2
            y=bump(z)
            flat=np.zeros_like(y)
            flat[0]=direct
            def cubic(c):
                return Q(0*y,c,r2)
            def second(c):
                return .25*w@(.5*(cubic(c+flat)-cubic(c-flat))-cubic(flat))
            h=w @ form(y,r2)
            self_raw=.25*w @ cubic(y)
            self_parts=.25*w@(-2*y[0]*y[1]**2/r2**4+4*y[0]**3/(3*r2**6))
            out.append([u,h,-.5*kernel*h,second(y),second(-y),second(0*y),self_raw,self_parts])
        rows.append(dict(signs=[i,j],K=kernel,direct=direct,out=out))
    return dict(n=n,rows=rows)


def wide():
    z,w=roots_legendre(144)
    a=b=ab=0.
    for left,right in [(0,.08),(.08,1.5),(1.5,2.5),(2.5,3.92),(3.92,4.)]:
        x=left+(right-left)*(1+z)/2
        weight=(right-left)*w/2
        r=np.clip(np.minimum(x,4-x)/.08,1e-10,1-1e-10)
        m=np.exp(-1/r)
        n=np.exp(-1/(1-r))
        step=m/(m+n)
        grad=(r**-2+(1-r)**-2)*m*n/(m+n)**2*np.sign(2-x)/.08
        f=np.sin(np.pi*x/4)
        g=np.pi/4*np.cos(np.pi*x/4)*step+f*grad
        f=f*step
        p,q,_=bump(x-2)
        a+=.5*weight@(g*g-1.75*f*f)
        b+=.5*weight@(q*q-1.75*p*p)
        ab+=.5*weight@(g*q-1.75*p*f)
    def energy(t):
        return a*(1-t)**2+b*t*t+2*ab*t*(1-t)
    t=brentq(energy,0.,1.,xtol=1e-14)
    return [a,b,ab,t,energy(t)]


def solve(n,eps):
    r=np.arange(n//4,31*n//4+1)/n
    initial=[]
    for z,sign in [(-r+1.5,-1),(r-4.5,1),(r-6.75,1)]:
        y,d,_=bump(z)
        initial.append(np.array([y,d if sign<0 else 0*d,d if sign>0 else 0*d]))
    bits=np.arange(8)[:,None]>>np.arange(3)&1
    W,D,E=eps*np.einsum('ij,jkl->kil',bits,np.array(initial))
    def diff(f):
        k=np.empty_like(f)
        k[:,3:-3]=((f[:,6:]-f[:,:-6])-9*(f[:,5:-1]-f[:,1:-5])
                   +45*(f[:,4:-2]-f[:,2:-4]))*(n/60)
        k[:,1:3]=(f[:,2:4]-f[:,:2])*(n/2)
        k[:,-3:-1]=(f[:,-2:]-f[:,-4:-2])*(n/2)
        k[:,0]=(-3*f[:,0]+4*f[:,1]-f[:,2])*(n/2)
        k[:,-1]=(3*f[:,-1]-4*f[:,-2]+f[:,-3])*(n/2)
        return k
    minimum=1.
    def rhs(y,d,e,r):
        nonlocal minimum
        rr=1/r
        a=(d+.5*y*rr)*rr
        b=(e-.5*y*rr)*rr
        minimum=min(minimum,float(np.min(1-4*a*b)))
        return 2*(b*b*diff(d)-a*a*diff(e)+2*a*b*(a-b))/(1+(a-b)**2),d+e
    h=1/n
    readings=[]
    for j in range(1,7*n//4+1):
        p,q=rhs(W,D,E,r)
        l,m=rhs(W[:,1:-1]+h*q[:,1:-1],D[:,:-2]+h*p[:,:-2],
                E[:,2:]+h*p[:,2:],r[1:-1])
        f,g=rhs(W[:,1:-1]+h*m,D[:,:-2]+h*l,E[:,2:]+h*l,r[1:-1])
        r=r[2:-2]
        s,t=rhs(W[:,2:-2]+2*h*g[:,1:-1],D[:,:-4]+2*h*f[:,:-2],
                E[:,4:]+2*h*f[:,2:],r)
        W=W[:,2:-2]+(h/3)*(q[:,2:-2]+2*(m+g)[:,1:-1]+t)
        D=D[:,:-4]+(h/3)*(p[:,:-4]+2*(l+f)[:,:-2]+s)
        E=E[:,4:]+(h/3)*(p[:,4:]+2*(l+f)[:,2:]+s)
        if j in (5*n//4,7*n//4):
            i=n//4
            if not (r[i]==2*j/n+.5): raise ValueError("solver condition")
            readings.append(dict(v=(4*j/n+.5),W=W[:,i].tolist(),D=D[:,i].tolist()))
    return dict(n=n,eps=eps,minimum=minimum,read=readings)


def compute():
    return dict(quad=[quadrature(n) for n in (96,160)],wide=wide(),
                waves=[solve(n,e) for n in (96,192) for e in (.04,.02)])
