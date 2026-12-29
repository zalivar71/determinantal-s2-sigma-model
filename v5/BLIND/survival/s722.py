from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
import json

root=Path(__file__).resolve().parents[1]
b=1.5
m=.00008
sets=[(s,t,m,0.) for s in (-1,0,1) for t in (-1,0,1)]+[(1,1,m,-6.),(1,1,0.,0.)]
h=.125
jlist=[0,2]


def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'


def step(x):
    a=np.exp(-1/np.maximum(x,1e-100))
    d=np.exp(-1/np.maximum(1-x,1e-100))
    return a/(a+d)


def deriv(x):
    a=np.exp(-1/x)
    d=np.exp(-1/(1-x))
    return a*d/(a+d)**2*(x**-2+(1-x)**-2)


def wave(n,j,pars):
    s,t,mu,offset=pars
    z,dw=roots_legendre(n)
    v=(1+z[:,None])/2
    phi=np.arange(8)*np.pi/4
    cp=np.cos(phi)
    sp=np.sin(phi)
    weights=dw*deriv(v[:,0])/2
    def U(X,Y,Z,T):
        # Azimuthal integration on each circle of the retarded sphere.
        value=X*X-Y*Y-1
        for i,zz in enumerate((2.5+v,-7-j/2-v)):
            r=np.sqrt(T*T-(zz-Z)**2)
            x=X+r*cp
            y=Y+r*sp
            vel=2*s*(b*(x+y)+mu*(x**2+y**2)) if i==0 else 2*t*(b*(-x+y)+offset)
            value+=.5*weights @ np.mean(vel,axis=1)
        return float(value)
    return U


def flux(U,x,y,z,T,c):
    ut=(U(x,y,z,T+h)-U(x,y,z,T-h))/(2*h)
    ux=(U(x+h,y,z,T)-U(x-h,y,z,T))/(2*h)
    uy=(U(x,y+h,z,T)-U(x,y-h,z,T))/(2*h)
    return -ut*np.array([uy-ux,uy+ux])/(c*np.sqrt(2))


def observe(n,j,pars):
    c=1/np.sqrt(1+(.4275 if j==0 else .3475)**2)
    U=wave(n,j,pars)
    means=[]
    for T in (25.,26.):
        means.append(np.mean([flux(U,x,y,-12,T,c) for x,y in [(2,1),(-2,-1),(1,-2),(-1,2)]],axis=0).tolist())
    through=0.
    for T in (25.,26.):
        for Z in (-12.5,-11.5):
            for x in (-np.sqrt(2),np.sqrt(2)):
                through+=.5*c*flux(U,x,x,Z,T,c)[0]
    val=U(0,0,0,25)
    grad=[]
    hes=[]
    for x,y in [(1,0),(0,1)]:
        plus,minus=U(x,y,0,25),U(-x,-y,0,25)
        grad.append((plus-minus)/2)
        hes.append(plus+minus-2*val)
    crit=val-.5*sum(u*u/q for u,q in zip(grad,hes))
    return dict(n=n,j=j,pars=list(pars),means=means,through=float(through),hes=hes,crit=crit)


def link(J):
    n=16384
    s=2*np.pi*(np.arange(n+1)+.371)/n
    A=np.sin(2*s)*(1+.55*np.cos(2*s)+.16*np.cos(s))
    chi=np.array([step(2-12*abs(np.angle(np.exp(1j*(s-j*np.pi/2))))/np.pi) for j in jlist])
    B=.2**2*(1-(np.array(J)+1)@chi)+1j*A
    jumps=np.angle(B[1:]*np.conj(B[:-1]))
    w=np.sqrt(B)
    w*=np.r_[1,np.cumprod(np.where(abs(w[1:]-w[:-1])<abs(w[1:]+w[:-1]),1,-1))]
    count=1 if abs(w[0]+w[-1])<abs(w[0]-w[-1]) else 2
    lk=None
    if count==2:
        height=-w.imag
        delta=np.sqrt(64+16*w.real-height**2)-np.sqrt(64-16*w.real-height**2)
        i=np.where(delta[:-1]*delta[1:]<0)[0]
        u=delta[i]/(delta[i]-delta[i+1])
        top=height[i]*(1-u)+height[i+1]*u
        lk=float(np.sign(top*(delta[i+1]-delta[i])).sum()/2)
    return dict(J=J,turns=float(jumps.sum()/(2*np.pi)),jump=float(max(abs(jumps))),count=count,link=lk)


def reflected():
    angle=2*np.arctan(4*.01**2)
    p=np.array([0.,0.,1.])
    q=np.array([np.sin(angle),0.,np.cos(angle)])
    m0=(p+q)/np.linalg.norm(p+q)
    normal=np.array([np.cos(angle/2),0.,-np.sin(angle/2)])
    O=np.eye(3)-2*np.outer(normal,normal)
    Y=np.array([[.2,.3,.1,-.4],[.3,.1,-.2,.4],[0.,0.,0.,0.]])
    eta=np.diag([-1.,1.,1.,1.])
    def tensor(X):
        g=eta+X.T @ X
        return eta-np.sqrt(-np.linalg.det(g))*np.linalg.inv(g)
    return [float(np.linalg.norm(d)) for d in (O @ p-q,O @ q-p,O @ m0-m0,tensor(O @ Y)-tensor(Y))]


def compute():
    data=[observe(n,j,pars) for n in (48,96) for j in jlist for pars in sets]
    def crit(j,i):
        return data[2*len(sets)+j*len(sets)+i]['crit']
    pairs=[(6,6),(6,8),(8,6),(8,8),(9,9),(10,10)]
    geo=[link([crit(0,i),crit(1,j)]) for i,j in pairs]
    geo.append(link([crit(0,8)-8,crit(1,8)-8]))
    return dict(b=b,m=m,data=data,geo=geo,reflected=reflected())
