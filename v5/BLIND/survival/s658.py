from pathlib import Path
from copy import deepcopy
import json
import numpy as np
from scipy.special import roots_legendre

a=.6
b=np.sqrt(1-a*a)
l0=a/b
c=b*b/(2*a)
adv=1/a
zeta=.65
p0=l0*zeta
j=16
pi=np.pi
mesh=(16,24,32)
quad=(32,64,128)
tilt=(.16,.08,.04,.02)
steps=(64,128,256,512)
sizes=(8,16,32,64)


def require(ok,key):
    if not ok:
        raise ValueError(key)


def err(x):
    return float(np.max(np.abs(x)))


def rms(x):
    return float(np.sqrt(np.mean(np.abs(x)**2)))


def dot(x,y):
    return np.sum(x*y,axis=-1)


def field(n,single):
    x,y,z=np.meshgrid(*([2*pi*np.arange(n)/n]*3),indexing='ij')
    k=np.fft.fftfreq(n,1/n)
    k[n//2]=0.
    K=np.stack(np.meshgrid(k,k,k,indexing='ij'),axis=-1)
    K2=dot(K,K)
    K2[K2==0]=1.
    def der(f,i):
        shape=[1]*f.ndim
        shape[i]=n
        return np.fft.ifft(np.fft.fft(f,axis=i)*(1j*k.reshape(shape)),axis=i).real
    def grad(f):
        return np.stack([der(f,i) for i in range(3)],axis=-1)
    def div(V):
        return sum(der(V[...,i],i) for i in range(3))
    def project(F):
        axes=(0,1,2)
        H=np.fft.fftn(F,axes=axes)
        H-=K*(dot(K,H)/K2)[...,None]
        H[0,0,0]=0
        return np.fft.ifftn(H,axes=axes).real
    g=.45+.25*np.sin(x)+.15*np.cos(y+z)
    phi=np.zeros_like(g) if single else .4*np.sin(y)+.2*np.cos(x-z)
    m=np.stack((np.sin(g)*np.cos(phi),np.sin(g)*np.sin(phi),np.cos(g)),axis=-1)
    mi=[der(m,i) for i in range(3)]
    lap=sum(der(mi[i],i) for i in range(3))
    B=np.stack([-(m[...,0]*v[...,1]-m[...,1]*v[...,0])/(1+m[...,2]) for v in mi],axis=-1)
    U=project(B)
    ms=c*np.cross(m,lap)+adv*sum(U[...,i,None]*mi[i] for i in range(3))
    Us=project(np.stack([-dot(m,np.cross(ms,v)) for v in mi],axis=-1))
    e=c*sum(dot(v,v) for v in mi)/2+adv*dot(U,U)/2
    stress=np.stack([np.stack([c*dot(mi[i],mi[h])+adv*U[...,i]*U[...,h]-(e if i==h else 0)
                   for h in range(3)],axis=-1) for i in range(3)],axis=-2)
    force=project(div(stress))
    curl=max(err(der(U[...,i],h)-der(U[...,h],i)+dot(m,np.cross(mi[h],mi[i])))
             for i,h in ((0,1),(1,2),(2,0)))
    energy_rate=np.mean(c*sum(dot(mi[i],der(ms,i)) for i in range(3))+adv*dot(U,Us))
    special=err(Us-c*project(div(grad(g))[...,None]*grad(g))) if single else None
    return dict(n=n,single=single,U=rms(U),rate=rms(Us),energy=np.mean(e),curl=curl,stress=err(force-Us),
                change=energy_rate,tangent=err(dot(ms,m)),phase=err(project(B+grad(np.cos(x+y)))-U),
                special=special)


def virial(n,L):
    x,w=roots_legendre(n)
    r=L*(1+x)/2
    wt=4*pi*r*r*L*w/2
    g=.9*np.exp(-r*r)
    gr=-2*r*g
    lap=(4*r*r-6)*g
    lapr=(20*r-8*r**3)*g
    z=np.cos(g)
    zr=-np.sin(g)*gr
    direct=-c*np.sum(wt*r*(np.sin(g)*lapr-z*gr*lap)/(1+z))
    rule=-c*np.sum(wt*((5*z-1)/(2*(1+z))*gr**2+3*zr**2/(1+z)**2))
    E=c*np.sum(wt*gr**2)/2
    low=E*(5*np.cos(.9)-1)/(1+np.cos(.9))
    return dict(n=n,L=L,energy=E,direct=direct,rule=rule,err=abs(direct-rule),bound=low)


def period(n):
    x,w=roots_legendre(n)
    sn=np.sin(pi*(1+x)/4)**2
    def read(rho):
        h=np.sqrt(1/b**2+rho*(1+p0**2))
        v=2*(l0*l0-p0*p0)/(l0*l0-rho+np.sqrt((l0*l0-rho)**2+4*rho*(l0*l0-p0*p0)))
        C=(l0*l0-p0*p0)/v
        dt=pi*w/np.sqrt(C+rho*v*sn)
        T=h*np.sum(dt)
        Phi=p0*np.sum(dt*(1/(1-v*sn)+rho))
        return T,Phi
    rows=[]
    for k in tilt:
        T,ang=read(k*k)
        rate=(ang-2*pi)/(k*k*T)
        pred=zeta*(adv-c)
        rows.append(dict(n=n,k=k,T=T,angle=ang,rate=rate,pred=pred,error=abs(rate-pred)))
    lo,hi=0.,.2
    target=2*pi*(1+1/j)
    require(read(lo)[1]<target<read(hi)[1],'bracket')
    for _ in range(58):
        mid=(lo+hi)/2
        if read(mid)[1]<target:
            lo=mid
        else:
            hi=mid
    rho=(lo+hi)/2
    T,ang=read(rho)
    return rows,dict(n=n,rho=rho,k=np.sqrt(rho),T=T,total=T*j,angle=ang,err=abs(ang-target))


def cycle(orbit,n):
    rho=orbit['rho']
    h=np.sqrt(1/b**2+rho*(1+p0**2))
    dt=orbit['T']/n
    init=np.array([1.,0.,0.,0.,-np.sqrt(l0**2-p0**2),p0])
    def curve(X):
        x,y,z,r,s,w=X
        return np.array([s*z-w*y-rho*p0*y,w*x-r*z+rho*p0*x,r*y-s*x,
                         rho*(z*y-p0*s),rho*(-z*x+p0*r),0.])/h
    def pair(X):
        return np.r_[X[:3],np.cross(X[3:],X[:3])]
    def turn(X):
        c0,s0=np.cos(2*pi/j),np.sin(2*pi/j)
        return (X.reshape(2,3)@np.array([[c0,s0,0],[-s0,c0,0],[0,0,1]])).ravel()
    X=init.copy()
    checks=0.
    move=0.
    for i in range(1,n*j+1):
        k1=curve(X)
        k2=curve(X+dt*k1/2)
        k3=curve(X+dt*k2/2)
        k4=curve(X+dt*k3)
        X+=dt*(k1+2*k2+2*k3+k4)/6
        N,L=X[:3],X[3:]
        checks=max(checks,abs(N @ N-1),abs(N @ L),abs(X[5]-p0),
                   abs(1+L @ L+rho*(1-N[2]**2+X[5]**2)-h*h))
        if i%n==0:
            move=max(move,np.linalg.norm(L/np.linalg.norm(L)-init[3:]/l0))
        if i==n:
            first=err(pair(X)-turn(pair(init)))
    last=err(pair(X)-pair(init))
    return dict(n=n,first=first,last=last,check=checks,move=move,error=max(first,last,checks))


def weak(R):
    y,w=roots_legendre(128)
    r=4*(1+y)
    wt=w*r*r*np.exp(-r*r)
    t=.8*R**2
    omega=np.sqrt(a*a+b*b*(r/R)**2)
    C,S=np.cos(omega*t),np.sin(omega*t)
    f=np.exp(1j*a*t)*(C-1j*omega/a*S)
    g=np.exp(1j*a*t)*(a/omega*S+1j*C)
    u=np.exp(-1j*c*r*r*.8)
    def value(x):
        return np.sqrt(np.sum(wt*np.abs(x)**2)/np.sum(wt))
    df,dg=value(f-u),value(g-1j*u)
    return dict(R=R,f=df,g=dg,error=max(df,dg))


def compute():
    periods=[]
    roots=[]
    for n in quad:
        v,x=period(n)
        periods+=v
        roots.append(x)
    return dict(fields=[field(n,q) for n in mesh for q in (False,True)],
                virial=[virial(n,L) for n in quad for L in (6.,8.)],
                periods=periods,roots=roots,cycle=[cycle(roots[-1],n) for n in steps],
                weak=[weak(R) for R in sizes])


def audit(d):
    require([len(d[k]) for k in ('fields','virial','periods','roots','cycle','weak')]==[6,6,12,3,4,4],'count')
    def ratio(seq):
        return seq[-1]['error']/max(seq[-2]['error'],1e-12)
    def gap(A,B,keys):
        return max(abs(A[k]-B[k]) for k in keys)
    A,B=d['fields'][-2:]
    require(A['U']>1e-4 and B['U']<1e-10 and min(A['rate'],B['rate'])>1e-4,'frozen')
    change=max(gap(x,y,('U','rate','energy')) for x,y in zip((A,B),d['fields'][-4:-2]))
    require(max(change,B['special'],*(abs(x[k]) for x in (A,B)
            for k in ('curl','stress','change','tangent','phase')))<2e-6,'field')
    x=d['virial'][-1]
    dv=max(gap(x,y,('direct','rule','energy')) for y in d['virial'][-3:-1])
    require(x['direct']<-.001 and -x['direct']>=x['bound'] and max(dv,x['err'],abs(x['direct']-x['rule']))<1e-8,'virial')
    q=d['periods']
    da=max(gap(x,y,('T','angle')) for x,y in zip(q[-4:],q[-8:-4]))
    require(q[-1]['pred']>0 and q[-1]['error']<.003 and ratio(q)<.35 and da<2e-10,'edge')
    require(all(x['err']<2e-10 for x in d['roots']),'root')
    z=d['cycle']
    require(z[-1]['move']>.3 and max(z[-1]['error'],z[-1]['last'])<2e-6 and ratio(z)<.15,'cycle')
    require(d['weak'][-1]['error']<.005 and ratio(d['weak'])<.35,'weak')
    return dict(field_change=change,virial_change=dv,angle_change=da,angle_ratio=ratio(q),
                cycle_ratio=ratio(z),weak_ratio=ratio(d['weak']))


def mutations(d):
    for k in ('frozen','virial','edge','cycle','weak'):
        q=deepcopy(d)
        if k=='frozen':
            q['fields'][-1]['rate']=0.
        if k=='virial':
            q['virial'][-1]['direct']=0.
        if k=='edge':
            q['periods'][-1]['pred']=-zeta*c
        if k=='cycle':
            q['cycle'][-1]['last']=1.
        if k=='weak':
            q['weak'][-1]['error']=1.
        yield q
