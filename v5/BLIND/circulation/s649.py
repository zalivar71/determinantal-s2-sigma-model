from math import sqrt,pi,sin,cos,exp
from copy import deepcopy
import numpy as np
from numpy.polynomial import chebyshev as cheb
from numpy.polynomial.legendre import leggauss
from scipy.special import j0,j1,jv,jvp,jn_zeros
from scipy.optimize import brentq

lam=.6
k0=lam/sqrt(3)
beta0=sqrt(lam**2-k0**2)
D0=5/beta0
root=float(jn_zeros(1,1)[0])
r0=root/beta0
star=1/beta0
a0=k0*abs(j0(root))
V0=pi**2*r0*r0/k0
I0=j0(root)**2*V0/2
eta=np.diag([-1.,1.,1.,1.])
half=pi/2


def gauss(n):
    x,w=leggauss(n)
    return (x+1)/2,w/2


def basis(N,x,d):
    q=np.eye(N+1)
    if d:
        q=cheb.chebder(q,m=d,scl=2,axis=0)
    return cheb.chebvander(2*x-1,N-d)@q


def harmonics(M,z,d):
    w=2*np.arange(M)+1
    return np.cos(np.outer(z,w)+d*pi/2)*w**d


def linear(n):
    x,w=gauss(n)
    r=r0*x[:,None]
    z=half*x[None,:]
    u=j1(beta0*r)*np.cos(z)
    p=beta0*jvp(1,beta0*r)*np.cos(z)
    q=-k0*j1(beta0*r)*np.sin(z)
    weight=4*pi*r*r0*half/k0*np.outer(w,w)
    vals=[np.sum(weight*term) for term in (u*u,p*p+u*u/r**2,q*q)]
    err=max(abs(t-target) for t,target in zip(vals,[I0,beta0**2*I0,k0**2*I0]))
    F=j1(1.)
    w2=(beta0**2*jvp(1,1.)**2+(beta0**2+lam**2)*F**2+a0**2)/2
    return dict(n=n,root=root,k0=k0,a0=a0,R=r0,V=V0,I=I0,integrals=vals,err=err,
                jac=-3*k0*I0*a0*V0,px=k0*k0*I0,W=4*k0*k0*I0,
                slope=-pi**2*r0*beta0**2*j0(root)**2/(2*k0),
                period=2*pi*star**2*w2/(lam*F**2))


def solve(N,M,k,eps):
    beta=sqrt(lam**2-k*k)
    x=.5*(1+np.cos(pi*np.arange(N+1)/(N+.5)))
    r=D0*np.sqrt(x)[:,None]
    z=half*(np.arange(M)+.5)/M
    H=harmonics(M,z,0)
    Hr=harmonics(M,z,1)
    B,X,Y=[basis(N,x,d) for d in range(3)]
    pmat=B+2*x[:,None]*X
    radial=(8*X+4*x[:,None]*Y)/D0**2
    freq=2*np.arange(M)+1
    lin=np.array([radial+(lam**2-k**2*m**2)*B for m in freq])
    lin[:,0,:]=B[0]
    inv=np.linalg.inv(lin)
    C=np.zeros((N+1,M))
    C[:,0]=np.linalg.solve(B,eps*j1(beta*r[:,0])/r[:,0])
    def step():
        f=r*(B @ C @ H.T)
        fr=pmat @ C @ H.T
        fz=k*r*(B @ C @ Hr.T)
        frr=r*(radial @ C @ H.T)-(fr-f/r)/r
        frz=k*(pmat @ C @ Hr.T)
        fzz=-k*k*r*((B @ C*freq**2)@H.T)
        residual=law(r,f,fr,fz,frr,frz,fzz)/r
        rhs=residual @ H*(2/M)
        rhs[0,:]=B[0]@C
        rhs[0,0]-=eps*j1(beta*D0)/D0
        return np.einsum('mij,jm->im',inv,rhs)
    for it in range(16):
        update=step()
        C-=update
        if np.max(abs(update))<2e-15:
            break
    return C,it+1


def law(r,f,p,q,rr,rz,zz):
    s=np.sin(f)
    sc=s*np.cos(f)
    L=1/r**2-lam**2
    A=1+L*s*s
    B=1+p*p+q*q
    ell=np.sqrt(A/B)
    er=(L*sc*p-s*s/r**3)/A-(p*rr+q*rz)/B
    ez=L*sc*q/A-(p*rz+q*zz)/B
    return ell*(rr+p/r+zz+er*p+ez*q)-L*sc/ell


def field(C,k,r,z,second=False):
    N,M=C.shape[0]-1,C.shape[1]
    r,z=np.broadcast_arrays(np.asarray(r),np.asarray(z))
    shape=r.shape
    r=r.ravel()
    z=z.ravel()
    x=(r/D0)**2
    B,X=[basis(N,x,d) for d in (0,1)]
    H,H1=[harmonics(M,z,d) for d in (0,1)]
    def dot(A,F):
        return np.sum((A @ C)*F,axis=1)
    m=B+2*x[:,None]*X
    out=[r*dot(B,H),dot(m,H),k*r*dot(B,H1)]
    if second:
        Y=basis(N,x,2)
        out.extend([r*dot(6*X+4*x[:,None]*Y,H)/D0**2,
                    k*dot(m,H1),k*k*r*dot(B,harmonics(M,z,2))])
    return tuple(i.reshape(shape) for i in out)


def integral(N,M,k,eps):
    C,it=solve(N,M,k,eps)
    x,w=gauss(2*N)
    z=half*x
    R=np.full_like(z,root/sqrt(lam**2-k*k))
    for _ in range(5):
        f,p,q=field(C,k,R,z)
        R-=f/p
    fs,ps,qs=field(C,k,R,z)
    Rz=-qs/ps
    r=x[:,None]*R
    f,p,q,rr,rz,zz=field(C,k,r,z,True)
    residual=np.max(abs(law(r,f,p,q,rr,rz,zz)))
    s=np.sin(f)
    ell=np.sqrt((1+(1/r**2-lam**2)*s*s)/(1+p*p+q*q))
    d=ell*(1+p*p+q*q)
    dv=4*pi*half/k*r*R*np.outer(w,w)
    px=np.sum(dv*(ell*p*p+s*s/(r*r*ell)))/2
    pz=np.sum(dv*ell*q*q)
    volume=np.sum(dv)
    b=(np.sum(d*dv)-px)/volume
    return locals()


def original(f,p,q,r,a):
    # At phi=t=0, spatial frame r,phi,z.
    s=sin(f)
    N=np.array([s,0.,cos(f)])
    K=np.cross([0.,0.,1.],N)
    E=np.array([cos(f),0.,-s])
    P=np.array([-lam*K,p*E,K/r,q*E])
    g=eta+P @ P.T
    d=sqrt(-np.linalg.det(g))
    B=d*np.linalg.inv(g)
    L=B @ P
    b=sqrt(1-a*a)
    w=-B[0,0]+a*(L[0]@K)-b
    J=-B[0,1:]+a*(L[1:]@K)
    T=-B[1:,1:]+b*np.eye(3)
    current=-np.cross(N,L[1:])
    return w,J,T,current


def metric(C,k,a):
    b=sqrt(1-a*a)
    r=star
    z=.35
    f,p,q=map(float,field(C,k,r,z))
    s=sin(f)
    ell=sqrt((1+(1/r**2-lam**2)*s*s)/(1+p*p+q*q))
    d=ell*(1+p*p+q*q)
    w,J,T,_=original(f,p,q,r,a)
    w0=d-b+lam*(lam+a)*s*s/ell
    v=np.array([p,0.,q])
    t=ell*np.outer(v,v)+(b-d)*np.eye(3)
    t[1,1]+=s*s/(r*r*ell)
    jp=(lam+a)*s*s/(r*ell)
    err=max(abs(w-w0),np.max(abs(J-[0.,jp,0.])),np.max(abs(T-t)),
            abs(2*pi*r*w/J[1]-2*pi*r*w0/jp))
    g=float(field(C,k,r,half)[2])
    _,flux,S,current=original(0.,0.,g,r,a)
    top=b-1/sqrt(1+g*g)
    return max(err,np.linalg.norm(flux),abs(S[2,2]-top),
               abs(current[2,1]+g/sqrt(1+g*g)),abs(np.sum(current[2]**2)+(b-top)**2-1))


def trial(N,M,eps):
    def split(k):
        a=integral(N,M,k,eps)
        return (a['pz']-a['px'])/eps**2
    k=brentq(split,.97*k0,1.03*k0,xtol=2e-14)
    v=integral(N,M,k,eps)
    C,R,Rz,r,z,w,x,ell,d,s,dv,b=[v[key] for key in
                            'C R Rz r z w x ell d s dv b'.split()]
    a=sqrt(1-b*b)
    wfull=d-b+lam*(lam+a)*s*s/ell
    W=np.sum(dv*wfull)/eps**2
    px,pz=v['px']/eps**2,v['pz']/eps**2
    D=np.sum(dv*(d-b))/eps**2
    wall=(b-1/np.sqrt(1+v['ps']**2+v['qs']**2))/eps**2
    # cap radius by removable division by cos at pi/2
    cap=root/sqrt(lam**2-k*k)
    for _ in range(5):
        _,_,q,_,rz,_=field(C,k,cap,half,True)
        cap-=float(q/rz)
    rc=cap*x
    fc,pc,qc=field(C,k,rc,half)
    top=(b-1/np.sqrt(1+qc**2))/eps**2
    mx=2*pi*half/k*np.sum(w*R**2*wall)
    mz_side=4*pi*half/k*np.sum(w*R*(-Rz)*(z/k)*wall)
    mz_top=4*pi*half/k*cap*np.sum(w*rc*top)
    mz=mz_side+mz_top
    slope=2*pi*half/k*np.sum(w*R*(2*v['qs']**2-v['ps']**2)/np.sqrt(
                            1+v['qs']**2+v['ps']**2))/eps**2
    F,P,Q=map(float,field(C,k,star,0.))
    E=sqrt((1+(star**-2-lam**2)*sin(F)**2)/(1+P*P+Q*Q))
    ww=E*(1+P*P+Q*Q)-b+lam*(lam+a)*sin(F)**2/E
    period=2*pi*star**2*E*ww/((lam+a)*sin(F)**2)
    return dict(N=N,M=M,eps=eps,k=k,a=a,A=a/eps,b=b,px=px,pz=pz,W=W,period=period,
                coeff=C.tolist(),it=v['it'],D=D,low=split(k-.01*k0),high=split(k+.01*k0),
                sign=min(np.min(s),np.min(-v['ps'])),edge=max(max(abs(v['fs'])),max(abs(fc))),
                residual=v['residual'],d=np.min(d),weight=np.min(wfull),cap=cap,
                Rmin=min(R),Rmax=max(R),wallMin=min(wall),wallMax=max(wall),
                topMin=min(top),topMax=max(top),mx=mx,mz=mz,ms=mz_side,mt=mz_top,
                slope=slope,metric=metric(C,k,a))


def probe(n,m):
    x,w=gauss(n)
    d,l=2.9/lam,.05/lam
    h=l/m
    t=d+h
    y=d+h*x
    def initial(r):
        g=np.exp(-l/(r-d))
        return -g*np.cos(k0*r),g*(k0*np.sin(k0*r)-l*np.cos(k0*r)/(r-d)**2)
    B,Bp=initial(y)
    e,ep=initial(t)
    v=beta0*np.sqrt((t-y)*(t+y))
    j=j0(v)
    jp=-beta0**2*j1(v)/(2*v)
    jpp=beta0**4*jv(2,v)/(4*v*v)
    G=2*t*jp-1j*lam*j
    Gt=2*jp+4*t*t*jpp-2j*lam*t*jp
    Gz=2*y*(2*t*jpp-1j*lam*jp)
    edge=-t*beta0**2/2-1j*lam
    z=.5*(ep+h*np.sum(w*Bp*G))
    alt=.5*(ep+e*edge+h*np.sum(w*B*Gz))
    dt=.5*(ep+e*edge+h*np.sum(w*B*Gt))
    origin=-1j*lam*np.exp(-1j*lam*t)
    flux=lambda q: float(-np.real((origin+dt).conjugate()*q))
    limit=lam*sin(lam*t)*ep/2
    return dict(n=n,m=m,t=t,flux=flux(z),opposite=flux(-alt),limit=limit,
                ratio=flux(z)/limit,error=abs(z-alt)/abs(z))


def compute():
    return dict(linear=[linear(n) for n in (24,36,48)],
                cells=[trial(N,M,e) for N,M in ((12,5),(18,7),(24,9)) for e in (.04,.08)],
                tests=[probe(n,m) for n in (24,48,96) for m in (4,8,16)])


def require(cond,key):
    if not cond:
        raise ValueError(key)


def audit(d):
    L,C,T=d['linear'],d['cells'],d['tests']
    require((len(L),len(C),len(T))==(3,6,9),'coverage')
    require(all(t['err']<1e-9 and t['slope']<0 and t['jac']<0 and
                 abs(t['W']-4*t['px'])<1e-9 for t in L),'linear')
    rows=[]
    for i,t in enumerate(C):
        diff=0.
        if i>1:
            diff=max(abs(t[k]-C[i-2][k])/(1+abs(C[i-2][k])) for k in
                     'k A px pz W period mx mz cap Rmin Rmax slope'.split())
        bal=max(abs(t[k]-t['D']) for k in ('px','pz'))
        wall=max(abs(t[k]) for k in ('mx','mz'))
        rows.append(dict(eps=t['eps'],N=t['N'],M=t['M'],change=diff,
                         balance=bal,wall=wall,res=t['residual'],metric=t['metric']))
        if i>=4:
            require(0<t['a']<1 and min(t['d'],t['weight'],t['sign'])>0,'regular')
            require(t['low']<0<t['high'],'detune')
            require(t['wallMin']<0<t['wallMax'] and t['topMin']<0<t['topMax']
                    and t['slope']<0,'traction')
            require(bal<2e-5 and wall<2e-5 and t['edge']<1e-9,'moment')
            require(t['residual']<2e-6 and diff<2e-5,'grid')
            require(t['metric']<1e-10,'metric')
    for key,ref in [('k',k0),('A',a0)]:
        require(abs(C[-2][key]-ref)<max(1e-8,.5*abs(C[-1][key]-ref)),'branch')
    for i in range(6,9):
        t=T[i]
        sign=-1 if t['m']==4 else 1
        require(t['t']<2*pi*star and sign*t['opposite']<0<sign*t['flux'],'cut')
        require(max(abs(t['ratio']-T[i-3]['ratio']),t['error'])<1e-7,'quadrature')
    require(abs(T[-1]['ratio']-1)<min(.1,abs(T[-3]['ratio']-1)),'limit')
    return rows


def mutations(d):
    for i in range(5):
        e=deepcopy(d)
        if i==0:
            e['linear'][-1]['W']+=1
        if i==1:
            e['cells'][-1]['low']=1
        if i==2:
            e['cells'][-1]['mx']=1
        if i==3:
            e['cells'][-1]['metric']=1
        if i==4:
            e['tests'][-1]['flux']=-1
        yield e

def separate(n,m):
    l=.05/lam
    d=2.9/lam
    t=d+l/m
    # y=x-z, scale the nonzero interval to the unit interval before
    # differentiating with respect to the endpoint t+z.
    u,w=gauss(n)
    h=t-d
    x=d+h*u
    B=-np.exp(-l/(x-d))*np.cos(k0*x)
    Bp=B*l/(x-d)**2+k0*np.exp(-l/(x-d))*np.sin(k0*x)
    s=t*t-x*x
    v=-beta0**2/4
    coeff=[1.]
    for j in range(1,14):
        coeff.append(coeff[-1]*v/j**2)
    from numpy.polynomial.polynomial import polyval,polyder
    J,Jp,Jpp=[polyval(s,polyder(coeff,i)) for i in range(3)]
    kernel=2*t*Jp-1j*lam*J
    shift=2*t*Jpp-1j*lam*Jp
    end=-np.exp(-l/h)*np.cos(k0*t)
    deriv=l*end/h**2+k0*np.exp(-l/h)*np.sin(k0*t)
    common=deriv+np.sum(w*(B+h*u*Bp)*kernel)
    dt=(common+h*np.sum(w*B*(2*Jp+2*(t-x*u)*shift)))/2
    dz=(common+h*np.sum(w*B*(2*x*(1-u)*shift)))/2
    base=-1j*lam*np.exp(-1j*lam*t)
    L=float(-(base.conjugate()*dz).real)
    Q=float(-(dt.conjugate()*dz).real)
    def direct(a):
        return float((abs(base+a*(dt-dz))**2-abs(base+a*(dt+dz))**2)/4)
    threshold=-L/Q
    fractions=[0.,.25,.5,1.]
    if 0<threshold<1:
        fractions+=[threshold/2,threshold,(1+threshold)/2]
    return dict(n=n,m=m,t=t,L=L,Q=Q,threshold=threshold,
                flux=direct(1.),half=direct(.5),dt=[dt.real,dt.imag],dz=[dz.real,dz.imag],
                fractions=fractions,values=[direct(a) for a in fractions])


def extra():
    out=[]
    for n in (48,96):
        low,high=1/8,1/4
        for _ in range(44):
            mid=(low+high)/2
            if separate(n,1/mid)['flux']>0:
                low=mid
            else:
                high=mid
        out.append(dict(n=n,rows=[separate(n,m) for m in (4,8,16)],
                        crossing=separate(n,2/(low+high))))
    return out


def confirm(out,raw):
    err=0.
    require(len(out)==2,'extra')
    for i,lev in enumerate(out):
        require(len(lev['rows'])==3,'samples')
        for q,p in zip(lev['rows'],raw['tests'][3+3*i:6+3*i]):
            err=max(err,abs(q['flux']-p['flux']))
            for a,x in zip(q['fractions'],q['values']):
                err=max(err,abs(a*q['L']+a*a*q['Q']-x))
            if 0<q['threshold']<1:
                lo,zero,hi=q['values'][-3:]
                require(lo*hi<0 and abs(zero)<1e-9,'fraction')
        r=lev['crossing']
        require(4<r['m']<8 and abs(r['flux'])<1e-9,'crossing')
    for x,y in zip(out[0]['rows'],out[1]['rows']):
        err=max([err,abs(x['Q']-y['Q']),abs(x['L']-y['L'])]+[abs(a-b) for a,b in zip(x['values'],y['values'])])
    diff=abs(out[0]['crossing']['t']-out[1]['crossing']['t'])
    require(diff<1e-8 and err<1e-9,'refinement')
    return dict(discrepancy=err,time_error=diff)


def damaged(out):
    test=deepcopy(out)
    test[1]['rows'][0]['Q']+=1
    return test
