from pathlib import Path
from copy import deepcopy
import json
import numpy as np
from scipy.special import roots_legendre

eta=np.diag([-1.,1.,1.,1.])
pi=np.pi
mesh=(6,10,14)
caps=(32,64,128)
steps=(.04,.02,.01,.005)


def require(ok,key):
    if not ok:
        raise ValueError(key)


def err(x):
    return float(np.max(np.abs(x)))


def tr(x):
    return np.swapaxes(x,-2,-1)


def matvec(M,x):
    return (M @ x[...,None])[...,0]


def dot(x,y):
    return np.sum(x*y,axis=-1)


def tensor(G,p):
    # G contains spatial derivatives in columns. p is the original tangent momentum.
    C=np.eye(G.shape[-2])+G @ tr(G)
    Cp=matvec(C,p)
    h=np.sqrt(np.linalg.det(C)+dot(p,Cp))
    V=Cp/h[...,None]
    X=np.concatenate([V[...,None],G],axis=-1)
    g=eta+tr(X)@X
    d=np.sqrt(-np.linalg.det(g))
    T=eta-d[...,None,None]*np.linalg.inv(g)
    return T,X,d


def invert(T):
    B=eta-T
    d=np.sqrt(-np.linalg.det(B))
    G=d[...,None,None]*np.linalg.inv(B)-eta
    h=1+T[...,0,0]
    S=T[...,0,1:]
    l2=h*h-np.linalg.det(np.eye(3)+G[...,1:,1:])-dot(S,S)
    alt=dot(B[...,0,:],matvec(G,B[...,0,:]))
    return S,l2,G,alt


def jets():
    rng=np.random.default_rng(656)
    x=rng.uniform(-.9,.9,(256,2,4))
    P=x[...,0]
    T,X,d=tensor(x[...,1:],P)
    S,l2,G,alt=invert(T)
    A=X[:,0,:,None]*X[:,1,None,:]-X[:,1,:,None]*X[:,0,None,:]
    pred=np.einsum('nik,njl->nijkl',G,G)-np.einsum('nil,njk->nijkl',G,G)
    mirror=x*np.array([1.,-1.])[None,:,None]
    U=tensor(mirror[...,1:],mirror[...,0])[0]
    return dict(n=len(x),mind=d.min(),gram=err(G-tr(X)@X),length=err(l2-dot(P,P)),
                other=err(alt-dot(P,P)),area=err(A[:,:, :,None,None]*A[:,None,None,:,:]-pred),
                mirror=err(U-T),momentum=err(S+matvec(tr(x[...,1:]),P)))


def bundle(n,mu):
    y,w=roots_legendre(n)
    ang=2*pi*np.arange(n)/n
    alpha,r,beta=[x.ravel() for x in np.meshgrid(ang,pi*(1+y)/4,ang,indexing='ij')]
    wt=np.broadcast_to(w[None,:,None],(n,n,n)).ravel()*(pi/4)*(2*pi/n)**2
    def read(a,r,b):
        theta=2*r
        phi=b-a
        vl=-a-b+mu*np.sin(theta)**2*np.sin(2*phi)
        l=.75+(0.2 if mu else 0)*np.cos(theta)
        p=l[...,None]*np.stack((np.cos(vl),np.sin(vl)),axis=-1)
        G=np.zeros((len(a),2,3),dtype=np.result_type(a,r,b))
        G[:,0,1]=2
        G[:,1,0]=-np.sin(theta)
        G[:,1,2]=np.sin(theta)
        return tensor(G,p)[0]
    S,l2,_,alt=invert(read(alpha,r,beta))
    deriv=[]
    for i in range(3):
        q=[alpha,r,beta]
        q[i]=q[i]+1.e-20j
        deriv.append(read(*q)[:,0,1:].imag/1.e-20)
    ds=np.stack(deriv,axis=1)
    def density(S,ds):
        C=ds-tr(ds)
        return dot(S,np.stack([C[:,1,2],C[:,2,0],C[:,0,1]],axis=1))
    value=density(S,ds)
    rev=density(S[:,::-1],ds[:,::-1,::-1])
    def integral(z):
        return np.sum(wt*z)/(16*pi**2)
    return dict(n=n,mu=mu,lmin=np.sqrt(l2.min()),length=err(l2-alt),
                H=integral(value/l2),reverse=integral(rev/l2),bare=integral(value/.75**2),
                area=integral(4*np.sin(2*r)))


def fold(n):
    z0,w0=roots_legendre(n)
    d=.25
    a=.6
    b=np.sqrt(1-a*a)
    rows=[]
    for lo,hi in ((-1.,-d),(-d,d),(d,1.)):
        z=lo+(z0+1)*(hi-lo)/2
        w=w0*(hi-lo)/2
        s=(abs(z)-d)/(1-d)
        f=np.zeros_like(z)
        fp=np.zeros_like(f)
        active=s>0
        f[active]=np.exp(1-1/s[active])
        fp[active]=np.sign(z[active])*f[active]/((1-d)*s[active]**2)
        phi=np.sin(3*z)
        cp,sp=np.cos(phi),np.sin(phi)
        def read(sign,south):
            c=sign*f
            dc=sign*fp
            r=np.sqrt(1-c*c)
            N=np.stack([r*cp,r*sp,c],axis=-1)
            K=np.cross(np.array([0.,0.,1.]),N)
            dz=np.stack([-dc*c/r*cp,-dc*c/r*sp,dc],axis=-1)
            G=np.stack([-K,dz,K],axis=-1)
            p=a/b*K
            T,X,_=tensor(G,p)
            S,l2,M,_=invert(T)
            F=dot(N,np.cross(X[:,:,2],X[:,:,3]))
            sq=M[:,2,2]*M[:,3,3]-M[:,2,3]**2
            # gamma0 on (alpha,z,beta). z decreases on the oriented r interval.
            ga=south-c
            gb=c-1.
            hpart=-np.sum(w*(ga*dc-gb*(-dc)))/4
            return dict(T=T,l=l2,q=dot(p,K),F=F,err=err(sq-F**2),hopf=hpart,
                        col=max(err(S[:,1]),err(S[:,0]+S[:,2])),area=-np.sum(w*F))
        U=read(np.sign(z),-1.)
        V=read(1.,1.)
        rows.append(dict(T=err(U['T']-V['T']),l=err(U['l']-V['l']),q=err(U['q']-V['q']),
                         square=max(U['err'],V['err']),col=max(U['col'],V['col']),
                         cap1=U['area'],cap0=V['area'],H1=U['hopf'],H0=V['hopf']))
    def maximum(key):
        return max(x[key] for x in rows)
    d1=sum(x['cap1'] for x in rows)/2
    d0=sum(x['cap0'] for x in rows)/2
    # Connection integrals along both oriented circles in units of 2 pi.
    circ1=(-1.-1.,-1.-1.)
    circ0=(1.-1.,1.-1.)
    return dict(n=n,T=maximum('T'),length=maximum('l'),q=maximum('q'),square=maximum('square'),
                col=maximum('col'),parts=rows,deg1=d1,deg0=d0,H1=sum(x['H1'] for x in rows),H0=sum(x['H0'] for x in rows),
                missing1=-sum(circ1)/4,missing0=-(circ0[0]-circ0[1])/4)


def curve(dt):
    v=.6
    s=.23
    k=np.array([.2,-.4,.3])
    cases=[]
    for r in (1.,.8):
        theta=s/r
        z=np.sqrt(1-r*r)
        c,sn=np.cos(theta),np.sin(theta)
        N=np.array([r*c,r*sn,z])
        U=np.array([-sn,c,0.])
        m=np.cross(N,U)
        dm=np.cross(N,np.array([-c/r,-sn/r,0.]))
        G=np.outer(U,k)
        p=v*np.sqrt((1+k @ k)/(1-v*v))*m
        T,X,d=tensor(G,p)
        def spatial(t):
            W=N+t*v*m
            L=np.linalg.norm(W)
            dn=np.outer(U+t*v*dm,k)
            return tr(dn)@(np.eye(3)-np.outer(W,W)/L**2)@dn/L**2
        rate=(spatial(dt)-spatial(-dt))/(2*dt)
        cases.append((T,rate,err(rate+2*v*z/r*np.outer(k,k)),err(X[:,0]-v*m)))
    return dict(step=dt,T=err(cases[0][0]-cases[1][0]),difference=err(cases[0][1]-cases[1][1]),
                error=max(c[2] for c in cases),speed=max(c[3] for c in cases))


def compute():
    return dict(jets=jets(),bundle=[bundle(n,mu) for n in mesh for mu in (0.,.4)],
                fold=[fold(n) for n in caps],curve=[curve(t) for t in steps])


def audit(d):
    j=d['jets']
    require(j['n']==256 and j['mind']>0 and max(j[k] for k in ('gram','length','other','area','mirror','momentum'))<2e-11,'inversion')
    require([len(d[k]) for k in ('bundle','fold','curve')]==[6,3,4],'count')
    changes=[]
    for a,b in zip(d['bundle'][-4:-2],d['bundle'][-2:]):
        changes.append(max(abs(a[k]-b[k]) for k in ('H','reverse','area','bare')))
        require(b['lmin']>.5 and max(abs(b['H']-1),abs(b['reverse']+1),abs(b['area']-1),b['length'])<1e-9,'integer')
    require(max(changes)<1e-8 and abs(d['bundle'][-1]['bare']-1)>1e-3,'weight')
    a,x=d['fold'][-2:]
    require(max(x[k] for k in ('T','length','q','col'))<2e-11 and x['square']<2e-8,'mechanics')
    changes2=max(abs(x[k]-a[k]) for k in ('deg1','deg0','H1','H0'))
    require(changes2<2e-7 and max(abs(x['deg1']-1),abs(x['deg0']),abs(x['H1']-1),abs(x['H0']),
            abs(x['H1']-x['missing1']),abs(x['H0']-x['missing0']))<2e-9,'parity')
    require(x['parts'][0]['cap1']*x['parts'][0]['cap0']<0<x['parts'][2]['cap1']*x['parts'][2]['cap0'],'sign')
    low,last=d['curve'][-2:]
    ratio=last['error']/max(1e-12,low['error'])
    require(max(last['T'],last['speed'])<2e-11 and last['difference']>.05 and last['error']<2e-5 and ratio<.35,'rate')
    return dict(bundle_change=max(changes),fold_change=changes2,rate_ratio=ratio)


def mutations(d):
    for k in ('inversion','integer','mechanics','parity','rate'):
        c=deepcopy(d)
        if k=='inversion':
            c['jets']['gram']=1.
        elif k=='integer':
            c['bundle'][-1]['reverse']=1.
        elif k=='mechanics':
            c['fold'][-1]['T']=.01
        elif k=='parity':
            c['fold'][-1]['H0']=1.
        else:
            c['curve'][-1]['difference']=0.
        yield c
