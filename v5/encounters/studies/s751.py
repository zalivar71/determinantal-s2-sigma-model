from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from numpy import sin,cos,tanh,cosh,sinh,exp,sqrt

p=Path(__file__).resolve().parents[1]
a,b=.6,.8
r=np.log(2.)
c,s=cosh(r),sinh(r)
v,h=s/c,1/c
xi=1.35
eps=2.e-4

def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def bump(u):
    u=np.asarray(u)
    t=u-1.5
    k=np.maximum(.25-t*t,.001)
    g=exp(4-1/k)
    return g,-2*t*g/k**2,g*(4*t*t/k**4-2/k**2-8*t*t/k**3)

def initial(x,l,e):
    def slope(X,q):
        z=e*bump(X/l)[1]
        return c*sin(q)*sqrt(1-z*z)-s*cos(q)*z
    start=2*np.arctan(exp(c*l))
    sol=solve_ivp(slope,(l,2*l),[start],rtol=2e-14+1e-14,atol=2e-15,
                  dense_output=True,method='DOP853',max_step=l/60)
    if not (sol.success): raise ValueError("numerical precondition")
    q=2*np.arctan(exp(c*x))
    inside=(x>=l)&(x<=2*l)
    q[inside]=sol.sol(x[inside])[0]
    right=x>2*l
    q[right]=2*np.arctan(np.tan(sol.y[0,-1]/2)*exp(c*(x[right]-2*l)))
    g,d,dd=bump(x/l)
    k=np.arcsin(e*d)
    w=e*dd/(l*cos(k))-s*sin(q)*cos(k)+c*cos(q)*sin(k)
    return np.array([q,w,k,np.zeros_like(x)])

def shoot(x,u,lo,hi,z):
    interp=CubicSpline(x,u[:2].T)
    from math import sin as sn,cos as cs
    def grid(edge):
        steps=int(np.ceil(abs(edge-z)/.002))
        val=interp(np.linspace(edge,z,steps*2+1))
        return (z-edge)/steps,list(zip(np.sin(val[:,0]).tolist(),np.cos(val[:,0]).tolist(),val[:,1].tolist()))
    left,right=grid(lo),grid(hi)
    def residual(R):
        C,S=float(cosh(R)),float(sinh(R))
        def f(q,k):
            a0,b0,w=q
            return w+S*a0*cs(k)-C*b0*sn(k)
        def one(step,U):
            y=0.
            for j in range(0,len(U)-2,2):
                k1=f(U[j],y)
                k2=f(U[j+1],y+step*k1/2)
                k3=f(U[j+1],y+step*k2/2)
                k4=f(U[j+2],y+step*k3)
                y+=step*(k1+2*k2+2*k3+k4)/6
            return y
        return one(*left)-one(*right)
    return brentq(residual,.6,.8,xtol=5.e-13)-r

def dx(u,d):
    return (np.roll(u,2,axis=0)-8*np.roll(u,1,axis=0)+8*np.roll(u,-1,axis=0)-np.roll(u,-2,axis=0))/(12*d)

def history(l,e,n):
    d=l/n
    x=np.arange(-6*n,6*n+1)*d
    u=initial(x,l,e)
    off=np.log(np.tan(u[0,-1]/2))-c*x[-1]
    def pure(t):
        y=c*x-s*t
        return np.array([2*np.arctan(exp(y)),-s/cosh(y),0*y,0*y])
    def rhs(t,U):
        base=pure(t)[::2]
        w=U[::2]
        lap=(-np.roll(w,2,axis=1)+16*np.roll(w,1,axis=1)-30*w+16*np.roll(w,-1,axis=1)-np.roll(w,-2,axis=1))/(12*d*d)
        out=np.empty_like(U)
        out[::2]=U[1::2]
        out[1::2]=lap-.5*(sin(2*(w+base))-sin(2*base))
        out[:,:2]=0
        y=c*x[-2:]-s*t
        out[0,-2:]=-s/cosh(y+off)+s/cosh(y)
        out[1,-2:]=s*s*(tanh(y)/cosh(y)-tanh(y+off)/cosh(y+off))
        out[2:,-2:]=0
        return out
    def read(t,U):
        q,w,k,j=U
        root=brentq(CubicSpline(x,q-np.pi/2),-l,3*l)
        m=-c*cos(q)*cos(k)-s*sin(q)*sin(k)
        # Exact continuation by pure tails with a constant displacement on the right.
        right=np.log(np.tan(q[-1]/2))
        left=np.log(np.tan(q[0]/2))
        Y=-(np.trapezoid(m,x)+np.logaddexp(0,2*left)-np.logaddexp(0,-2*right))/(2*c)
        f=dx(q,d)-j-c*sin(q)*cos(k)+s*cos(q)*sin(k)
        g=w-dx(k,d)+s*sin(q)*cos(k)-c*cos(q)*sin(k)
        bad=max(np.max(abs(z[5:-5])) for z in (f,g))
        return dict(t=t,shift=(root-v*t)/e,Y=Y,defect=bad)
    rows=[read(0.,u)]
    dr=[]
    if n==128 and l==.4:
        dr=[shoot(x,u,-2*l,w*l,0.) for w in (xi,2.1)]
    U=u-pure(0.)
    start=0.
    for stop in (xi*l/(1+v),2*l):
        steps=int(np.ceil((stop-start)/(.4*d)))
        dt=(stop-start)/steps
        for i in range(steps):
            t=start+dt*i
            k1=rhs(t,U)
            k2=rhs(t+dt/2,U+dt*k1/2)
            k3=rhs(t+dt/2,U+dt*k2/2)
            k4=rhs(t+dt,U+dt*k3)
            U+=dt*(k1+2*k2+2*k3+k4)/6
        start=stop
        u=U+pure(stop)
        rows.append(read(stop,u))
        if dr:
            z=stop*v
            dr.extend(shoot(x,u,z-l*w,z+l*w,z) for w in (1.1,2.2,4.4))
    return dict(n=n,l=l,e=e,rows=rows,dr=dr)

def sphere(n):
    l=.4
    x=np.arange(-30*n,30*n+1)*l/n
    q,w,k,j=initial(x,l,eps)
    lam=eps*l*bump(x/l)[0]
    m=np.array([cos(lam),x*0,sin(lam)]).T
    E=np.array([0*x,1+0*x,0*x]).T
    F=np.cross(m,E)
    D=cos(q[:,None])*E-sin(q[:,None])*F
    L=np.cross(m,D)
    N=v*m-h*D
    EN=cos(k[:,None])*(h*m+v*D)+sin(k[:,None])*L
    NT=cos(q[:,None])*EN
    MT=cos(k[:,None])*E
    NX,MX,LX=(dx(z,l/n) for z in (N,m,L))
    # Local nonconstant characteristic lengths, through the same spacetime cut T=0
    Ap=a-.04*exp(-x*x)
    Cp=sqrt(1-Ap*Ap)
    H=2/(Cp+b)
    P=(Cp-b)/(Cp+b)
    Z=(Ap+a)/2
    B=(Ap-a)/2
    def mech(f,ft,fx):
        pi=H[:,None]*(Z[:,None]*ft+B[:,None]*fx)
        grad=H[:,None]*(B[:,None]*ft+Z[:,None]*fx)
        p0=-(pi*grad).sum(axis=1)
        H0=sqrt(1+(pi*pi+grad*grad).sum(axis=1)+p0*p0)
        W=H0-b-a*np.cross(f,pi)[:,2]
        J=p0-a*np.cross(f,(p0[:,None]*pi-grad)/H0[:,None])[:,2]
        return H0,p0,W,J
    Hn,pn,wn,jn=mech(N,NT,NX)
    Hm,pm,wm,jm=mech(m,MT,MX)
    # dx/dX,dt/dX at T=0; pull back w dx-j dt
    dtime=(1/Ap-1/a)/2
    dspace=P/H*dtime+(1/Ap+1/a)/(2*H)
    flow=(wn-wm)*dspace-(jn-jm)*dtime
    cur=np.cross(m,MT)-np.cross(N,NT)+h*LX
    phi=np.unwrap(np.angle((N[:,0]+1j*N[:,1])*(m[:,0]-1j*m[:,1])))
    def norm(a0):
        return np.max(abs(a0[4:-4]))
    speed=.27
    # L_T from L_+ and L_- in the n,D frame (direct derivatives below)
    LT=-cos(q[:,None])*sin(k[:,None])*N-(c*sin(q)*cos(k)-s*cos(q)*sin(k))[:,None]*(h*m+v*D)
    rate=(speed-P/H)*H
    dT=Z+B*rate
    dX=B+Z*rate
    moving=jn-jm-speed*(wn-wm)
    flux=a*h*(dT*LT[:,2]+dX*LX[:,2])
    return dict(n=n,motion=norm(moving-flux),jmax=norm(moving),H=norm(Hn-H),p=norm(pn-pm),pmax=norm(pn),
                current=norm(cur),form=norm(flow+a*h*LX[:,2]),
                W=np.trapezoid(flow[4:-4],x[4:-4]),phase=a/b*(phi[-1]-phi[0]),
                edge=np.interp(1.35*l,x,flow))

def outside():
    x=np.linspace(-8,8,4001)
    u=initial(x,.4,0.)
    out=[]
    for D in (2.,3.,4.):
        f=bump(x-D+1)[0]
        u[1]=-s/cosh(c*x)+eps*f
        out.append([D,shoot(x,u,-7,D+1.1,0.)/eps,-.5*np.trapezoid(f/cosh(c*x),x)])
    return out

def compute():
    return dict(hist=[history(l,e,n) for l in (.4,.2,.1) for n in (64,128) for e in (eps,-eps)],
                fields=[sphere(n) for n in (64,128,256)],outside=outside(),
                limit=-bump(xi)[1]/(2*c))
