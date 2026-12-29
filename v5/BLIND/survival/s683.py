import json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq, root

P=Path(__file__).resolve().parents[1]
pi=np.pi


def encode(x):
    return json.dumps(x,default=float,sort_keys=True,allow_nan=False,indent=2)+'\n'


def straight(n,N):
    x=np.arange(-22*N,22*N+1)/(n*N)
    s=1/np.cosh(n*x)**2
    X=np.exp(2*x)*np.sinc(1/n)
    f=lambda k:np.sum(.5*s/N*(X-1)*s/(1+k*k*s/X))
    k=brentq(f,1.e-4,100,xtol=1.e-14)
    ell=np.sqrt(n**3*np.sin(pi/n)/pi)/k
    r=ell*np.exp(x)
    g=n*n*s/r**2
    p=k*k*s
    w=1+p/(1+g)
    dp=2*pi*r*r/(n*N)
    return dict(n=n,N=N,k=k,ell=ell,transverse=dp@(g*w),parallel=dp@(p*w),
                work=dp@(p+g),left=f(k/2),right=f(2*k),small=f(0),
                ratio=(dp@(g*w))/(dp@(p+g)),threshold=(s @ s)/np.sum(s*s*X))


def smooth(x):
    a=1/x-1/(1-x)
    b=np.exp(-abs(a))
    return np.where(a>0,1/(1+b),b/(1+b)), -b/(1+b)**2*(1/x**2+1/(1-x)**2)


def grid(N):
    t,w=leggauss(N)
    alpha=np.arange(N//3)*(2*pi/(N//3))
    return (t[:,None]+1)/2,w[:,None]/2,np.cos(alpha),np.sin(alpha)


def columns(Nc,nodes,params,sign=1.):
    k,scale,c=params
    R=Nc/k
    ell=scale*np.sqrt(8/pi)/k
    u=c/R
    L=np.sqrt(R)
    t,w,ca,sa=nodes
    # Fixed r quadrature at a given R. Use independent panels at the taper.
    def stack(*args):
        return np.concatenate(args,axis=0)
    r=stack(ell*t,ell+(L-ell)*t,L*(1+t))
    weight=stack(ell*w,(L-ell)*w,L*w)*r*2*pi/ca.size
    cut,der=smooth(t)
    zero=np.zeros_like(t)
    one=zero+1
    b=(ell/r)**2
    a=b*stack(one,one,cut)
    S=2*a/(1+a*a)
    th_r=2*(b*stack(zero,zero,der/L)-2*a/r)/(1+a*a)
    J=1+r*ca/R
    K=S+np.zeros_like(J)
    X=(th_r*ca,2*S*sa/r)
    Y=(th_r*sa,S*(-2*ca/r+u))
    Z=(0*J,sign*k*K/J)
    return R,ell,weight,J,r*sa/R,K,X,Y,Z


def solve_data(Nc,nodes,params,xi=0.,eta=0.,sign=1.):
    R,ell,weight,J,y,K,X,Y,Z=columns(Nc,nodes,params,sign)
    k=sign*params[0]
    V=(-xi*Y[0],-(1+eta)*k*K-xi*Y[1])
    aa=1+X[0]**2+Y[0]**2-V[0]**2
    ab=X[0]*X[1]+Y[0]*Y[1]-V[0]*V[1]
    bb=1+X[1]**2+Y[1]**2+Z[1]**2-V[1]**2
    d=np.sqrt(aa*bb-ab*ab)
    def pair(A,B):
        return (bb*A[0]*B[0]+aa*A[1]*B[1]-ab*(A[0]*B[1]+A[1]*B[0]))/d
    h=d+pair(V,V)
    wt=weight*J
    integ=lambda x:np.sum(wt*x)
    def dot(A,B):
        return integ(h/d*pair(A,B))
    def mult(a,U):
        return a*U[0],a*U[1]
    # Cosine and sine parts of -G(e_x cross position)/R.
    dxc=mult(y,Z)
    dxs=(y*X[0]-J*Y[0],y*X[1]-J*Y[1])
    U=mult(J,Z)
    # P_x with L_x and L_y. The common factors 1/2 follow from the azimuth.
    bx=(-dot(X,dxc)+dot(Z,dxs))/2
    by=(dot(X,dxs)+dot(Z,dxc))/2
    lx=(dot(dxc,dxc)+dot(dxs,dxs))/2
    mz=dot(Y,Y)
    mx=(dot(X,X)+dot(Z,Z))/2
    return dict(work=integ(h-1),Q=integ(pair(V,U))/k,pz=-integ(pair(V,Y)),
                stress=np.sum(weight*(pair(Z,Z)+1-d)),gap=d.min(),
                mz=mz-dot(Y,U)**2/dot(U,U),mx=mx-(bx**2+by**2)/lx,
                rawz=mz,rawx=mx,ell=ell,R=R)


def ring(Nc,N,k0):
    nodes=grid(N)
    def residual(args):
        r=solve_data(Nc,nodes,args)
        return [r['mz']-r['mx'],r['stress'],r['pz']*r['R']]
    sol=root(residual,[k0,1.,1.5],tol=1.e-11)
    if max(abs(x) for x in residual(sol.x))>1.e-7:
        raise ValueError(sol.message)
    k,b,c=sol.x
    data=solve_data(Nc,nodes,sol.x)
    flat=solve_data(Nc,nodes,[k,b,0.])
    tests=[]
    for step in (0.03,0.015):
        trial=[]
        for sign in (-1,1):
            def evaluate(args):
                return solve_data(Nc,nodes,sol.x,*args)
            def match(args):
                r=evaluate(args)
                return [r['pz']-sign*step,r['Q']-data['Q']]
            ans=root(match,[sign*step/data['mz'],0.],tol=1.e-10)
            r=evaluate(ans.x)
            trial.append(dict(xi=ans.x[0],err=max(abs(q) for q in match(ans.x)),
                              dE=r['work']-data['work'],speed=r['pz']/r['work']))
        tests.append(dict(step=step,trials=trial,second=sum(v['dE'] for v in trial)/step**2))
    return dict(Nc=Nc,N=N,k=k,b=b,c=c,rawP=flat['pz'],tests=tests,**data)


def phase(k,ell):
    r=6*ell
    x=np.linspace(-8,8,4001)
    g=4/np.cosh(2*x)**2/(ell*np.exp(x))**2
    S2=1/np.cosh(2*x)**2
    wt=np.exp(2*x)*S2
    c=np.sum(wt*(1+k*k*S2/(1+g)))/np.sum(wt/(1+g))
    def current(x,y,eps):
        R=np.hypot(x,y)
        s=1/np.cosh(2*np.log(R/ell))**2
        g=4*s/(R*R)
        normal=np.array([-y,x])/R
        J=1+eps*x
        grad=-2*normal/R+np.array([0.,eps*c])
        Agrad=grad+g*normal.dot(grad)*normal
        D=1+g+s*(grad.dot(Agrad)+(1+g)*k*k*(1/J**2-1))
        return J*s*Agrad/np.sqrt(D)
    tests=[]
    for y in [r,2*r,4*r]:
        h=1e-4*y
        def div(e):
            return ((current(h,y,e)-current(-h,y,e))[0]+
                    (current(0.,y+h,e)-current(0.,y-h,e))[1])/(2*h)
        eps=1e-5/y
        val=(div(eps)-div(-eps))/(2*eps)
        tests.append(val*y*np.cosh(2*np.log(y/ell))**2)
    return dict(c=c,measured=tests,limit=2-4*c)


def compute():
    st=[straight(n,N) for n in (2,3,6,12) for N in (32,64)]
    return dict(straight=st,rings=[ring(n,N,st[1]['k']) for n in (128,512) for N in (48,96)],
                phase=phase(st[1]['k'],st[1]['ell']))
