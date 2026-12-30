from pathlib import Path
import json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp

p=Path(__file__).resolve().parents[1]
a,b=.6,.8

def encode(z):
    return json.dumps(z,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def rates(l):
    return .5*(1/l+l),.5*(1/l-l)

def build(x,L):
    k,s=rates(L)
    u=np.exp(k[:,None]*x/2).astype(complex)
    v=1j/u
    C=(-1.)**(len(L)+1+np.arange(len(L)))
    E=np.ones_like(x,dtype=complex)
    plus=minus=np.zeros_like(x)
    n=e=np.zeros_like(x)
    f=np.ones_like(x)
    for j,m in enumerate(L):
        g=u[j]-C[j]*v[j]
        S=-g/g.conjugate()
        new=S/E
        plus=plus+m*S.imag
        minus=-minus-(new/E).imag/m
        D1=new.real*e-new.imag*f
        cross=new.imag*e+new.real*f
        D=n/k[j]+s[j]/k[j]*D1
        n,e,f=(s[j]*n-D1)/k[j], E.real*D+E.imag*cross, -E.imag*D+E.real*cross
        def add(w):
            return (L[:,None]*w+m*S*w.conjugate())/(L[:,None]+m)
        u,v=add(u),add(v)
        E=new
    deriv=np.array([np.prod([(l-m)/(l+m) for m in L if m!=l])/(2*l) for l in L])
    # G1+iG2 from (11), using the unrotated normalized left column.
    square=u*u/E
    G=-(k/(deriv*C*(1+L*L)))[:,None]*(square.imag+1j*square.real)
    return E,.5*(plus+minus),n,e,f,G

def solve(x,L,E,w,R,delta,angle=0.):
    # Coupled batches are independent scalar roots. Newton on each sample.
    active=np.tile(L,(len(delta),1))
    psi=angle*np.exp(-.4*x*x)
    data=CubicSpline(x,np.array([E.real,E.imag,w,R.real,R.imag,psi,-.8*x*psi]).T)
    def det(m):
        k,s=rates(m)
        def one(sign):
            def step(t,h):
                C,S,t0,u,v,y,dy=data(t)
                q=k*(C+delta[:,None]*(u+1j*v))-1j*s*S
                col=h.reshape(q.shape)
                return (.5*((1j*(t0+dy)-sign*k)*col+np.exp(1j*y)*q.conjugate()*col.conjugate())).ravel()
            start=np.full(m.size,1.+0j if sign==1 or E[-1].real<0 else 1.j)*np.exp(.5j*psi[0])
            sol=solve_ivp(step,(-sign*x[-1],0.),start,rtol=4e-12,atol=2e-14,
                          max_step=.065,method='DOP853')
            if not (sol.success): raise ValueError("numerical precondition")
            return sol.y[:,-1].reshape(m.shape)
        return (one(1).conjugate()*one(-1)).imag
    W=det(active)
    for _ in range(3):
        h=2.e-6
        F=det(np.hstack((active,active+h,active-h)))
        z,l,r=np.split(F,3,axis=1)
        active-=z*(2*h)/(l-r)
    return 2*np.arctan(active),np.max(abs(W[0]))

def case(L,B,count):
    k,s=rates(L)
    vel=s/k
    x=np.linspace(-B,B,2*B*count+1)
    E,w,n,e,f,G=build(x,L)
    def integ(u):
        return np.trapezoid(u,x,axis=-1)
    weight=np.exp(1-1/np.maximum(1-(x/4)**2,.001))
    gram=integ((G[:,None,:].conjugate()*G[None,:,:]).real*weight)
    target=np.array([1.,0.]) if len(L)==2 else np.array([vel[1]-vel[2],vel[2]-vel[0],vel[0]-vel[1]])
    R=(np.linalg.solve(gram,target) @ G)*weight
    slope=integ((G.conjugate()*R).real)
    # R is in units a/b; x grid uses X.  Recover Lambda times initial curvature.
    LamE=1/b
    LamF=b
    # Lambda = diag(1/b,b) for V=a cos(theta) E, N_x=(a/b) sin(theta) F.
    R0=a/b*R
    Nyy=R0.real/LamE+1j*R0.imag/LamF
    D=np.sqrt((1+(a/b*E.imag)**2)*(1-(a*E.real)**2))
    force=D*(Nyy.real/(1-(a*E.real)**2)+1j*Nyy.imag/(1+(a/b*E.imag)**2))
    delta=np.array([0.,.0004,-.0004,.0002,-.0002])
    angles,det0=solve(x,L,E,w,R,delta)
    rotated,_=solve(x,L,E,w,R,delta,.83)
    frame=max(abs(n*n+e*e+f*f-1))
    def sums(r):
        Nx=1j*a/b*E.imag
        Pi=a/b*(E.real+r*R)
        Q=f*Pi.real-e*Pi.imag
        P=-(Nx.conjugate()*Pi).real
        H=np.sqrt(1+abs(Nx)**2+abs(Pi)**2+P*P)
        return np.array([b/a*integ(P),b/a*integ(H-a*Q-b)])
    def control(r):
        return np.array([b/a*integ(-a/b*E.imag*r.imag),
                         b/a*integ(a*((E.real-f)*r.real+e*r.imag))])
    generic=control(a/b*G[0]*weight)
    rows=[]
    for j in (1,3):
        t=delta[j]
        sec=(angles[j]-angles[j+1])/(2*t)
        p0,w0=sums(0.)
        p1,w1=sums(t)
        p2,w2=sums(-t)
        defect=w1-w0-2*a*sum(np.sin(angles[j])-np.sin(angles[0]))
        rows.append(dict(step=t,derivative=sec.tolist(),error=max(abs(sec-target)),
                         sums=[(p1-p2)/(2*t),(w1-w2)/(2*t)],D=defect,
                         rem=b*(p1-p0)-2*a*sum(angles[j]-angles[0])))
    return dict(n=len(L),B=B,count=count,L=L.tolist(),base=max(abs(angles[0]-2*np.arctan(L))),
                target=target.tolist(),gram=np.linalg.eigvalsh(gram).tolist(),projection=slope.tolist(),
                gauge=max(abs(rotated-angles).ravel()),force=max(abs(force-R0)),frame=frame,det=det0,
                response=control(R0).tolist(),generic=generic.tolist(),rows=rows)

def transverse():
    X=np.array([.5,-.4])
    Y=np.array([.2,.7])
    V=np.array([.31,.16])
    DtX=np.array([.08,.18])
    DxK=np.array([.15,-.11])
    DyK=np.array([.18,.4])
    J=np.array([[0.,-1.],[1.,0.]])
    def wedge(u,v):
        return v @ J @ u
    def sym(u):
        j,m=u
        return np.array([[j,-m],[-m,-j]])
    G=np.stack((X,Y),axis=1)
    Q=np.eye(2)+G @ G.T-np.outer(V,V)
    Lam=np.sqrt(np.linalg.det(Q))*np.linalg.inv(Q)
    Pi=Lam @ V
    k,s=rates(.37)
    L=.5*sym(k*Pi-s*X)
    M=.5*sym(k*(Lam @ X)-s*V)
    Lt=.5*sym(k*(DxK+DyK)-s*DtX)
    Mx=.5*sym(k*DxK-s*DtX)
    cur=Lt-Mx+L @ M-M @ L-.5*wedge(V,X)*J
    simple=k/2*sym(DyK)
    full=simple+k*s/2*wedge(Y,Lam @ Y)*J
    return dict(error=np.max(abs(cur-full)),omitted=np.max(abs(cur-simple)))

def compute():
    return dict(curvature=transverse(),cases=[case(np.array(L),B,n) for L in ((.30,.72),(.24,.47,.79))
                       for B,n in ((7,80),(13,160))])
