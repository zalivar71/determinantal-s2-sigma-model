from copy import deepcopy
from itertools import permutations, product
import numpy as np
from numpy.polynomial.legendre import leggauss

pi=np.pi
eps=.12
b=.7
rates=[.1,.23]
hs=[.04,.02,.01]
angles=np.arange(16)*2*pi/16
eta=np.diag([-1.,1.,1.])


def jet(q,l):
    t,x,y=q
    w=x+1j*y
    if l:
        u=0.
        v=np.zeros(3)
        H=np.zeros((3,3))
        for m,f,c in ((1,l,1.),(3,3*l-1,b)):
            A=c*eps*np.exp(-1j*f*t)
            B=A*w**m
            Bx=A*m*w**(m-1)
            Bxx=A*m*(m-1)*w**(m-2) if m>1 else 0.
            u+=B.real
            v+=np.real([-1j*f*B,Bx,1j*Bx])
            H+=np.real([[-f*f*B,-1j*f*Bx,f*Bx],
                        [-1j*f*Bx,Bxx,1j*Bxx],[f*Bx,1j*Bxx,-Bxx]])
    else:
        c,s=np.cos(t),np.sin(t)
        u=eps*(x*x+y*y+.5*c*(x*x-y*y))
        v=eps*np.array([-.5*s*(x*x-y*y),x*(2+c),y*(2-c)])
        H=eps*np.array([[-.5*c*(x*x-y*y),-s*x,s*y],
                        [-s*x,2+c,0.],[s*y,0.,2-c]])
    D=1+v @ eta @ v
    Z=(v @ eta @ H @ eta @ v)/D-np.trace(eta @ H)
    return u,v/np.sqrt(D),D,Z


def diff(fun,h):
    return (fun(-2*h)-8*fun(-h)+8*fun(h)-fun(2*h))/(12*h)


def divergence(q,l,h):
    t,x,y=q
    T=2*pi if l else pi
    w=(x+1j*y)*np.exp(1j*(l*T if l else pi/2))
    u,v,D,z=jet(q,l)
    U,V,G,Z=jet((t+T,w.real,w.imag),l)
    n,N=np.exp(1j*u),np.exp(1j*U)
    delta=max(abs(n-N),abs(v[0]*n-V[0]*N),abs(z-Z))
    j=0.
    for i,e in enumerate(np.eye(3)):
        j-=eta[i,i]*diff(lambda r:jet(q+r*e,l)[1][i],h)
    return dict(l=l,t=t,x=x,y=y,h=h,D=D,delta=delta,j=j,pred=z/np.sqrt(D))


def shape(l,t,h):
    def val(w,index):
        u,v,_,_=jet((t,w.real,w.imag),l)
        return u if not index else v[0]
    A,B=[sum(e*diff(lambda r:val(r*e,i),h) for e in [1.,1j]) for i in [0,1]]
    err=max(abs(A/eps-np.exp(1j*l*t)),
            abs(B*np.sqrt(1+eps**2)/(eps*l)-1j*np.exp(1j*l*t)))
    u=[val(.3*A/abs(A)*np.exp(1j*s),0) for s in angles]
    z=2*np.mean(u*np.exp(-3j*angles))/(eps*.3**3)
    return dict(l=l,t=t,h=h,axes=err,real=z.real,imag=z.imag,
                err=abs(z-b*np.exp(1j*t)))


def moments(l,n,inner=False):
    a,g=leggauss(n)
    if inner:
        r,G=.25*(1+a),.25*g
        chi=np.ones_like(r)
    else:
        r,G=np.r_[4*(1+a),8.5+.5*a],np.r_[4*g,.5*g]
        s=(1+a)/2
        chi=np.r_[np.ones(n),1/(1+np.exp(np.clip(1/(1-s)-1/s,-600,600)))]
    vol=(G*r**2*chi**2)[:,None]*g[None,:]
    z=r[:,None]*a
    rho=r[:,None]*np.sqrt(1-a*a)
    m=3*l-1
    U=rho*np.cos(l*z)
    V=rho**3*np.cos(m*z)
    pos=pi*l*np.sum(vol*U**2)
    neg=pi*3*m*np.sum(vol*V**2)
    return pos,neg,U,V,vol


def direct(data,l,beta):
    pos,neg,U,V,vol=data
    j=0.
    for s in angles:
        p=l*U*np.sin(s)+beta*(3*l-1)*V*np.sin(3*s)
        du=-U*np.sin(s)-3*beta*V*np.sin(3*s)
        j-=np.sum(vol*p*du)
    return 2*pi*j/(len(angles)*pos)


def balance(l,n):
    data=moments(l,n)
    pos,neg=data[:2]
    beta=np.sqrt(-pos/neg)
    low,root,high=[direct(data,l,beta*d) for d in (.9,1.,1.1)]
    return dict(l=l,n=n,pos=pos,neg=neg,beta=beta,low=low,root=root,high=high,
                inner=direct(moments(l,n,True),l,beta))


def diag(t):
    return np.array([[2+np.cos(t),2-np.cos(t),-4.],[-np.sin(t),np.sin(t),0.]])


def sphere(t):
    c,w=leggauss(12)
    U,P=diag(t)
    en=out=0.
    for a in angles:
        r=np.sqrt(1-c*c)
        X=np.array([r*np.cos(a),r*np.sin(a),c])
        v=U[:,None]*X
        p=.5*P@(X*X)
        en+=np.sum(v*v*w)*.5/5
        out-=np.sum(w*p*(X*v).sum(axis=0))
    gap=min(np.linalg.norm(diag(t)[:,i]-diag(t)[:,j]) for i,j in [(0,1),(0,2),(1,2)])
    return dict(t=t,en=en*2*pi/16,out=out*2*pi/16,gap=gap)


def matches():
    result=[]
    for perm in permutations(range(3)):
        for sig in product([-1,1],repeat=3):
            Q=np.eye(3)[list(perm)]@np.diag(sig)
            if np.linalg.det(Q)<0:
                continue
            if max(np.linalg.norm(Q.T @ np.diag(b)@Q-np.diag(a))
                   for a,b in zip(diag(0),diag(pi)))<1e-11:
                result.append(Q.tolist())
    return result


def compute():
    return dict(jets=[divergence(np.array(q),l,h) for l in rates+[0.]
                      for q in [(0.,0.,0.),(.37,.25,-.18),(1.2,-.31,.17)] for h in hs],
                shapes=[shape(l,t,h) for l in rates for t in (0.,.37,1.2,pi,2*pi) for h in hs],
                balance=[balance(l,n) for l in rates for n in (32,64,96)],
                spheres=[sphere(t) for t in np.arange(5)*pi/4],matches=matches())


def need(x,key):
    if not x:
        raise ValueError(key)


def audit(d):
    j,s,bals,sp,qs=[d[f] for f in ('jets','shapes','balance','spheres','matches')]
    need([len(x) for x in [j,s,bals,sp]]==[27,30,6,5],'coverage')
    tab=[]
    for i,h in enumerate(hs):
        jj,ss=j[i::3],s[i::3]
        tab.append(dict(h=h,div=max(abs(r['j']-r['pred']) for r in jj),
                        axes=max(r['axes'] for r in ss),shape=max(r['err'] for r in ss)))
    v=tab[-1]
    dj=max(abs(a['j']-b['j']) for a,b in zip(j[1::3],j[2::3]))
    ds=max(abs(a[f]-b[f]) for a,b in zip(s[1::3],s[2::3]) for f in ('real','imag','axes'))
    need(max(r['delta'] for r in j)<2e-11 and min(r['D'] for r in j)>.5,'pair')
    need(max(dj,v['div'])<2e-7 and abs(j[20]['j'])>.4,'normal')
    need(max(ds,v['axes'],v['shape'])<1e-6,'frame')
    db=max(abs(a['beta']/b['beta']-1) for a,b in zip(bals[1::3],bals[2::3]))
    need(db<1e-7,'mesh')
    for r in bals:
        need(max(abs(r[f]-(1-u*u)) for f,u in zip(('low','root','high'),(.9,1.,1.1)))<1e-10
             and r['inner']>.9,'moment')
    for r in sp:
        t=r['t']
        need(max(abs(r['en']-2*pi/15*(24+2*np.cos(t)**2)),
                 abs(r['out']-8*pi/15*np.cos(t)*np.sin(t)))<1e-11 and r['gap']>=1.9,'sphere')
    need(len(qs)==4 and np.eye(3).tolist() not in qs,'swap')
    return dict(grids=tab,dj=dj,ds=ds,db=db,count=len(qs),
                delta=max(r['delta'] for r in j),Dmin=min(r['D'] for r in j))


def mutations(d):
    for group,i,f in [('jets',2,'j'),('shapes',2,'err'),('balance',2,'root')]:
        bad=deepcopy(d)
        bad[group][i][f]+=1.
        yield bad
    bad=deepcopy(d)
    bad['matches'].pop()
    yield bad
