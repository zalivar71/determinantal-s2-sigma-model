"""Three finite quadratures on the interaction regions, no field integration."""
from pathlib import Path
import math
import json
import numpy as np


def encode(obj):
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)+'\n'


def coeff(z):
    h=1-z*z
    k=math.atanh(z)
    f=.25+3/8*(h+h*h*k/z)
    p=3/8*(-2*z-4*h*k+h/z-h*h*k/(z*z))
    return np.array([-2*f-z*p,p])


def profile(x,delta):
    y=1/(1-x*x)
    h=np.sqrt(delta)*np.exp(1-y)
    l=-2*x*y*y
    return h,h*l/delta,h*(l*l-2*y*y-8*x*x*y**3)/(delta*delta)


def derivatives(prof,r,sgn):
    # F=-A(t-r-R1)/r or G=B(t+s-R2)/s
    a,b,c=prof
    val=sgn*a/r
    ft=sgn*b/r
    fr=(b-val)/r
    tt=sgn*c/r
    tr=(c-ft)/r
    rr=tt-2*fr/r
    return val,ft,fr,tt,tr,rr


def source(f,g,c,r):
    val,_,fr,tt,tr,rr=f
    _,gt,gr,*_=g
    return val*(gr**2-gt**2)-(gt*gt*tt-2*c*gt*gr*tr+gr*gr*(c*c*rr+(1-c*c)*fr/r))


def action(aa,bb,lam,d,y):
    r=(lam+d*y)/2
    s=(lam-d*y)/2
    c=(r*r+s*s-d*d)/(2*r*s)
    a,at,ar=-aa[0]/r,-aa[1]/r,aa[1]/r+aa[0]/r**2
    b,bt,bs=bb[0]/s,bb[1]/s,bb[1]/s-bb[0]/s**2
    U=(ar-at)*(ar+at)
    V=(bs-bt)*(bs+bt)
    Z=c*ar*bs-at*bt
    return np.pi*r*s*(.5*Z*Z-.25*U*V-a*b*Z)


root=Path(__file__).resolve().parents[1]
gauss=np.polynomial.legendre.leggauss

def interaction(z,delta,N):
    x,w=gauss(N)
    L=4.
    d=L*z
    aa=profile(x[:,None],delta)
    bb=profile(x[None,:],delta)
    u=delta*x[:,None]
    lam=L+delta*x[None,:]-u
    I=delta*np.sum(aa[1][:,0]**2*w)
    W=delta**2*np.outer(w,w)
    scale=16*np.pi*I**2/L**3
    total=np.zeros((3,3))
    local=0.
    h=1.e-19
    for y,weight in zip(x,w):
        r=(lam+d*y)/2
        s=(lam-d*y)/2
        c=(r*r+s*s-d*d)/(2*r*s)
        n=(s*s-r*r-d*d)/(2*r*d)
        q=(s*s-r*r+d*d)/(2*s*d)
        f=derivatives(aa,r,-1)
        g=derivatives(bb,s,1)
        V=weight*np.pi*r*s*W
        SF=V*source(f,g,c,r)
        SG=V*source(g,f,c,s)
        a,t,b,tt,tr,rr=f
        l,m,k=g[:3]
        Y=r*t+(r+u)*b
        total[0]+=[np.sum(t*SF),-np.sum(n*b*SF),np.sum(n*Y*SF)/L]
        local+=np.sum(q*(s*m+(r+u)*k)*SG)/L
        total[1]+=[np.sum(m*SG),-np.sum(q*k*SG),np.sum(((q*s-d)*m+q*(r+u)*k)*SG)/L]
        dt=n*(r*tt+b+(r+u)*tr)
        dr=n*(t+r*tr+(r+u)*rr)
        dZ=-m*dt+k*(c*dr+(q-n*c)*Y/r)
        Z=c*b*k-t*m
        dI=Z*dZ-.5*(b*dr-t*dt)*(k*k-m*m)-n*Y*l*Z-a*l*dZ
        total[2]+=[weight*np.sum(W*action(aa,bb,lam+1j*h,d,y).imag)/h,
                   weight*np.sum(W*action(aa,bb,lam,d+1j*h,y).imag)/h,np.sum(V*dI)/L]
    total/=scale
    h1=1.5*z*(1-z*z)**2*np.sum(w*(1-x*x)/(1-z*z*x*x)**4)
    h2=1.5*(1-z*z)**2*np.sum(w*(x+z)/(1+z*x)/(1-z*z*x*x)**3)
    target=np.r_[coeff(z),h1]
    return dict(n=N,z=z,width=delta,values=total.tolist(),target=target.tolist(),scale=scale,
                wrong_origin=local/scale+total[0,2],symmetry=abs(h1-h2),balance=max(abs(total[0]+total[1])),
                variation=max(abs(total[0]-total[2])),error=max(abs(total[0]-target)))

def rank():
    L=np.array([1.,1.3,1.7,2.1])
    rho=.001
    M=np.array([L**0,-2/L**4,2/L**3])
    kernel=np.array([(-1)**i*np.linalg.det(np.delete(M,i,axis=1)) for i in range(4)])
    kernel/=np.linalg.norm(kernel)
    x,w=gauss(40)
    def transfer(y):
        D=y.reshape(4,3)
        r2=np.sum(D*D,axis=1)
        q=rho**2*r2/L**2
        # exact f evaluated by its power series through the twelfth power of q
        a=np.array([1.,-1.]+[3/((2*n-3)*(2*n-1)*(2*n+1)) for n in range(2,13)])
        e=np.polynomial.polynomial.polyval(q,-2*np.arange(2,14)*a[1:])
        b=np.polynomial.polynomial.polyval(q,2*np.arange(1,13)*a[1:])
        k=1.5*(1-q)**2*((1-x*x)/(1-q[:,None]*x*x)**4 @ w)
        return np.r_[D.sum(axis=0),(b/L**4) @ D,(k/L**3) @ D,(e*r2/L**5).sum()]
    def jac(y):
        return np.column_stack([transfer(y+1j*1e-18*h).imag*1e18 for h in np.eye(12)])
    def fit(y,goal,n):
        for i in range(n):
            J=jac(y)
            y=y+np.linalg.lstsq(J[:len(goal)],goal-transfer(y)[:len(goal)],rcond=None)[0]
        return y
    start=fit(np.outer(kernel,[1.,0.,0.]).ravel(),np.zeros(9),4)
    base=transfer(start)
    rows=[]
    for kick,shift in [(0.,0.),(0.,.002),(.002,0.),(.002,.002)]:
        goal=np.zeros(10)
        goal[[3,7,9]]=kick,shift,base[-1]
        point=fit(start.copy(),goal,6)
        value=transfer(point)
        sv=np.linalg.svd(jac(point),compute_uv=False)
        # Re-evaluate without the power series, using the original angular integrals.
        D=rho*point.reshape(4,3)
        z=np.linalg.norm(D,axis=1)/L
        v=z[:,None]**2
        den=1-v*x*x
        f=.5*(1-v)**2/den**3
        fp=2*z[:,None]*f*(-2/(1-v)+3*x*x/den)
        h=3*f*(x+z[:,None])/(1+z[:,None]*x)
        E=(((-2*f-z[:,None]*fp) @ w)/L**3+2/L**3).sum()/rho**2
        P=((fp @ w)/(z*L**4)) @ D/rho
        K=((h @ w)/(z*L**3)) @ D/rho
        cross=np.cross(P,K)
        dist=np.linalg.norm(cross)/kick if kick else np.linalg.norm(K)
        rows.append(dict(kick=kick,shift=shift,D=D.tolist(),result=value.tolist(),
                    min_sv=sv[-1],error=max(abs(goal-value)),distance=dist,
                    check=max(abs(np.r_[P,K,E]-value[3:])),origin=max(abs(np.cross(P,K+5.25*P)-cross))))
    return dict(L=L.tolist(),rho=rho,minor=np.linalg.det(M[:,:3]),kernel=kernel.tolist(),
                curvature=8*np.sum(kernel**2/L**5),rows=rows)
def edge():
    # axisymmetric a(p,m)=a0(p)+a1(p)m+a2(p)m^2, m=cos(theta)
    y,w=gauss(20)
    p=.4+.6*y[:,None]
    m=y[None,:]
    u=1+p+p**2*m+p*m*m
    t=1+2*p*m+m*m
    b=p*p+2*p*m
    lap=2*p*(1-m*m)-2*m*b
    g=t*(u-lap)
    W=2*np.pi*.6*np.outer(w,w)
    a=np.array([(W*g).sum(),(W*(m*g-t*b*(1-m*m))).sum()])
    def boundary(p):
        val=(1+p+p*p*y+p*y*y)**2+(1-y*y)*(p*p+2*p*y)**2
        return np.pi*np.array([w @ val,w @ (y*val)])
    return dict(direct=a.tolist(),boundary=(boundary(1.)-boundary(-.2)).tolist(),lost=(W*t*b*(1-m*m)).sum())
def compute():
    return dict(pair=[interaction(z,h,n) for n in (64,96,128) for h in (.06,.02) for z in (.25,.6)],
                rank=rank(),edge=edge())
