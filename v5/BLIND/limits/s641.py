from copy import deepcopy
import numpy as np
from numpy.polynomial.legendre import leggauss

angles=[.3,.6,.9]
radii=[16,32,64,128]
pi=np.pi
h=1e-20


def kernel(s,n):
    x,w=leggauss(n)
    num=2*pi*(w @ np.exp(-s*s*(1-x)))
    exact=-2*pi*np.expm1(-2*s*s)/(s*s)
    return dict(s=s,n=n,num=num,exact=exact)


def bands(a):
    b=np.sqrt(1-a*a)
    r=2.**np.arange(31)*b/a
    k=(a/b*2.**(np.arange(-160,41)/4))[:,None]
    phase=-r*np.expm1(-2*(k*r)**2)/b
    wide=phase*np.sqrt(a*a+b*b*k*k)/(b*k)
    fac=b*b/(a*r*r)
    short=-np.expm1(-2.)*r/b
    long=short*np.sqrt(a*a+(b/r)**2)*r/b
    return dict(a=a,phase=np.max((phase*fac).sum(axis=1)),
                wide=np.max((wide*fac).sum(axis=1)),
                ratio=np.max(wide/(r/b+np.sqrt(2)*a*r*r/b**2)),
                last_u=(short*fac)[-1],last_f=(long*fac)[-1])


def sim(x,m):
    return (x[0]+x[-1]+4*x[1:-1:2].sum()+2*x[2:-1:2].sum())/(3*m)


def start(a,r,m,L):
    b=np.sqrt(1-a*a)
    q=a/b
    y=np.arange(L*m+1)/m
    F=np.exp(-y*y)/r**1.5
    lim=np.sqrt(2*b/(a*a*(pi/2)**1.5))

    def cost(A):
        f=A*F
        num=(q*np.tan(f))**2+(2*y*f/r)**2
        w=num/(np.sqrt(1/b**2+num)+1/b)
        dens=4*pi*r**3*w*y*y
        return sim(dens,m),sim(dens[:m+1],m)

    left,right=0.,2*lim
    for _ in range(60):
        A=(left+right)/2
        if cost(A)[0]<1:
            left=A
        else:
            right=A
    W,inside=cost(A)
    f=A*F[0]
    ut=q/np.cos(f)**2/np.sqrt(1+q*q/np.cos(f)**2)-a
    return dict(a=a,R=r,m=m,L=L,A=A,lim=lim,W=W,share=inside/W,drive=ut/f**2)


def price(z):
    p,l,f=z[0],z[4],z[5]
    U,V=z[1:4],z[6:]
    q=.75+p
    M=q*U+l*V
    g=np.cross(U,V)
    return np.sqrt(1+q*q/np.cos(f)**2+l*l+V @ V+np.cos(f)**2*(U @ U+g @ g)+M @ M)-.6*q-.8


def residual(r):
    a,b=.6,.8
    z=np.r_[np.array([.8,.2,-.4,.6])/r**2,np.array([.65,-.55,.3,.1,-.2])/r**1.5]
    dw=np.array([price(z+1j*h*d).imag/h for d in np.eye(9)])
    grad=z*np.array([b**3,1/b,1/b,1/b,b,a*a/b,b,b,b])
    q=.75+z[0]
    c=np.cos(z[5])
    P=np.array([q/c,z[4]])
    G=np.stack([z[1:4]*c,z[6:]])
    C=np.eye(2)+G @ G.T
    V=C @ P/np.sqrt(np.linalg.det(C)+P @ C @ P)
    J=np.column_stack([V,G])
    g=np.diag([-1.,1.,1.,1.])+J.T @ J
    d=np.sqrt(-np.linalg.det(g))
    mom=-d*(J @ np.linalg.inv(g))[:,0]
    err=abs(price(z)-(mom @ V+d-a*c*mom[0]-b))
    return dict(R=r,err=err,rp=np.linalg.norm((dw-grad)[:4]),rf=np.linalg.norm((dw-grad)[4:]))


def weight(delta,R,t,n):
    z,g=leggauss(n)
    r=t*R
    Q=1-delta
    s2=R**2+r**2
    k=s2**(-Q/2)
    avg=.5*g@(s2+.75**2+1.5*r*z)**(-Q/2)
    # h=(3-Q)k+Q R^2 k/s^2
    def neg_lap(j):
        return j*s2**(-j/2-2)*(3*R**2+(1-j)*r*r)
    lap=neg_lap(Q)
    lh=(3-Q)*lap+Q*R**2*neg_lap(Q+2)
    div=(3-Q*r*r/s2)*k
    a,b,q0=.6,.8,.75
    f,l=-.08,.04
    errs=[]
    for rho in [q0,q0+.07]:
        q=np.cos(f)*np.sqrt(rho**2-l*l)
        H=np.sqrt(1+rho*rho)
        Y=np.array([.05,f,q-q0,l])
        X=np.array([q/np.cos(f)**2/H-a,l/H,0.,-q*q*np.sin(f)/(np.cos(f)**3*H)])
        def test(Y):
            u,v,p,m=Y
            c=np.cos(v)
            Qp=q0+p
            P=np.sqrt((Qp/c)**2+m*m)
            psi=u+np.arctan(m*np.sin(v)/(P*c+Qp/c))
            return div*q0*(psi-u)+k*(P-q0)*psi
        deriv=test(Y+1j*h*X).imag/h
        Z=div*(Y[2:]@X[:2]-(H-a*q-b))
        want=div*(b-1/H)-(div*q0+k*(rho-q0))*(rho/H-a)
        errs.append(abs(Z-deriv-want))
    return dict(delta=delta,R=R,t=t,n=n,k=k,avg=avg,lap=lap,lh=lh,err=max(errs))


def compute():
    return dict(kernel=[kernel(s,n) for s in [.02,.5,2.,6.] for n in (24,48,72)],
                bands=[bands(a) for a in angles],
                start=[start(a,r,m,L) for a in angles for r in radii
                       for m,L in [(32,6),(64,6),(128,6),(128,8)]],
                jets=[residual(r) for r in radii],
                weight=[weight(d,R,t,n) for d in [.25,.6] for R in [1,5]
                        for t in (0.,.5,2.,8.) for n in (32,64)])


def need(x,key):
    if not x:
        raise ValueError(key)


def audit(d):
    k,b,s,j,w=[d[f] for f in ('kernel','bands','start','jets','weight')]
    need(list(map(len,[k,b,s,j,w]))==[12,3,48,4,32],'count')
    err=max(abs(r['num']/r['exact']-1) for r in k[2::3])
    grid=max(abs(r['num']/t['num']-1) for r,t in zip(k[1::3],k[2::3]))
    need(max(err,grid)<1e-10,'kernel')
    for r in b:
        need(max(r['wide'],r['phase'])<=8 and r['ratio']<=1 and r['last_u']<1e-8
             and abs(r['last_f']+np.exp(-2)-1)<1e-10,'bands')
    for r in s:
        need(abs(r['W']-1)<1e-10 and r['share']>.4,'budget')
        if r['R']==128:
            need(abs(r['A']/r['lim']-1)<.003 and abs(r['drive']-r['a']*(1-r['a']**2/2))<1e-4,'wide')
    drift=max(abs(r[f]-t[f]) for i in [1,2] for r,t in zip(s[i::4],s[i+1::4])
              for f in ('W','share','A'))
    need(drift<1e-6,'mesh')
    rp=j[-2]['rp']/j[-1]['rp']
    rf=j[-2]['rf']/j[-1]['rf']
    need(6<rp<10 and 8<rf<15 and max(r['err'] for r in j)<1e-11,'jets')
    dw=max(abs(r['avg']-t['avg']) for r,t in zip(w[::2],w[1::2]))
    need(dw<1e-10 and all(r['avg']<=r['k']+1e-12 and r['lh']>=r['delta']*r['lap']>0
                           and r['err']<2e-11 for r in w),'weight')
    return dict(err=err,grid=grid,drift=drift,rp=rp,rf=rf,dw=dw,
                frame=max(r['err'] for r in w),gap=min(r['k']-r['avg'] for r in w))


def mutations(d):
    for group,i,f in [('bands',0,'wide'),('start',2,'share'),('jets',3,'rf'),('weight',0,'err')]:
        bad=deepcopy(d)
        bad[group][i][f]+=10.
        yield bad
