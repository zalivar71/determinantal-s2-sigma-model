from copy import deepcopy
import numpy as np

pi=np.pi
R,k,nu,delta=5.,2,.25,.03
sizes=(32,64,96)
lams=(.04,.02,.01)
mus=(.2,0.,-.2)
steps=(.02,.01,.005)
norm=np.linalg.norm


def dot(a,b):
    return np.sum(a*b,axis=-1)


def mv(A,x):
    return np.einsum('...ij,...j->...i',A,x)


def outer(x,y):
    return x[...,None]*y[...,None,:]


def grid(n):
    az=2*pi*np.arange(n//2)/(n//2)
    x,w=np.polynomial.legendre.leggauss(n)
    pairs=((0.,.25),(.25,.36),(.36,1.))
    s=np.concatenate([(a+b+(b-a)*x)/2 for a,b in pairs])
    weight=np.concatenate([w*(b-a)/2 for a,b in pairs])
    z=(np.sqrt(s[:,None])*np.exp(1j*az)).ravel()
    return z.real,z.imag,np.repeat(weight*pi/len(az),len(az))


def disk(u,v,lam):
    s=u*u+v*v
    t=np.clip((s-.36)/.64,1e-5,1-1e-5)
    a=np.exp(-1/t)
    c=np.exp(-1/(1-t))
    B=c/(a+c)
    Bs=-B*(a/(a+c))*(1/t**2+1/(1-t)**2)/.64
    z=u+1j*v
    w=lam*B*z
    den=1+abs(w)**2
    F=np.stack([2*w.real,2*w.imag,1-abs(w)**2],axis=1)/den[:,None]

    def derivative(dw):
        ds=2*(w.conjugate()*dw).real
        return (np.stack([2*dw.real,2*dw.imag,-ds],axis=1)-F*ds[:,None])/den[:,None]

    U=derivative(lam*(B+2*u*Bs*z))
    V=derivative(lam*(1j*B+2*v*Bs*z))
    d=np.maximum(.25-s,1e-5)
    b=np.exp(1-.25/d)
    bs=-.25*b/d**2
    bss=b*(.25**2/d**4-.5/d**3)
    sigma=lam**2*b-bs-2*u*u*bss
    p=U*(delta*den**2*sigma)[:,None]
    return F,U,V,p,B,b


def placement(phi,mu):
    t=k*phi
    s,c=np.sin(t),np.cos(t)
    return 1+mu*s**3,nu*s*s*c,3*mu*k*s*s*c,nu*k*s*(2-3*s*s)


def jet(u,v,data,phi,mu):
    F,U,V,p,_,_=data
    a,c,da,dc=placement(phi,mu)
    h=np.sqrt(R*R+2*R*(a*u+c))
    Fphi=-(U*((da*u+dc)/a)[:,None]-V*(v*da/a)[:,None])
    G=np.stack([U*(h/(R*a))[:,None],V*a,Fphi/h[:,None]],axis=-1)
    M=np.eye(3)+G @ G.swapaxes(1,2)
    det=np.linalg.det(M)
    H=np.sqrt(det+dot(p,mv(M,p)))
    speed=mv(M,p)/H[:,None]
    L=M-outer(speed,speed)
    D=np.linalg.det(L)
    if np.min(D)<=0:
        raise ValueError('D')
    direct=np.sqrt(D)[:,None,None]*np.linalg.inv(L)
    alt=(det[:,None,None]*np.linalg.inv(M)+outer(p,p))/H[:,None,None]
    return h,Fphi,direct,alt,speed,D,M,H


def sample():
    u,v=np.array([.17]),np.array([.12])
    data=disk(u,v,.04)
    F,U,V,p,_,_=data
    phi,mu=.48,.2
    a,c,da,dc=placement(phi,mu)
    x,y=a*u+c,v/a
    h,Z,L,alt,speed,D,M,H=jet(u,v,data,phi,mu)
    residual=Z+U*((da*u+dc)/a)[:,None]-V*(da*v/a)[:,None]
    det=np.linalg.det(np.diag([a,1/a]))
    def pulled(t):
        A,C,_,_=placement(t,mu)
        xx,yy=A*u+C,v/A
        result=disk((xx-C)/A,yy*A,.04)
        return result[3]*(A*(1/A))
    line=(pulled(phi+.01)-pulled(phi-.01))/.02
    compression=.7
    return dict(canonical=norm(disk((x-c)/a,y*a,.04)[3]*det-p),
                div=norm(line),legendre=norm(mv(L,speed)-p),
                correct=norm((p/compression)*compression-p)/norm(p),
                scalar=norm(p*compression-p)/norm(p),D=D[0],
                free=dot(residual,mv(np.linalg.inv(M),residual))[0],
                price=H[0]-np.sqrt(np.linalg.det(M))[0],jac=det)


def moments(u,v,w,data,n,lam,mu):
    F,U,V,p,B,b=data
    pu,pv=dot(p,U),dot(p,V)
    L=4*delta*lam**4*(w @ b)
    Q=norm(R*(w @ np.cross(F,p)))
    phi=2*pi*np.arange(2*n)/(2*n)
    a,c,da,dc=placement(phi,mu)
    # Integrate the affine coefficients of -p dot N_phi before summing in phi.
    J=2*pi*R*np.mean((w@(u*pu))*da/a+(w @ pu)*dc/a-(w@(v*pv))*da/a)
    ref=2*pi*R*L*np.mean(c*da/a**2)
    return dict(n=n,lam=lam,mu=mu,Q=Q,L=L,Lu=w @ pu,Lv=w @ pv,J=J,ref=ref)


def response(u,v,w,data,n,lam):
    F,U,V,p,B,b=data
    h,Z,L,alt,speed,D,M,H=jet(u,v,data,0.,.2)
    W=h**-2
    C=4*R*(w@(u*B*W**2))
    integral=w@(W*np.cross(F,mv(alt,U))[:,1])
    start=-2*nu*k*k*R*integral
    h2,_,_,alt2,*_=jet(u,v,data,pi/k,.2)
    end=2*nu*k*k*R*(w@(np.cross(F,mv(alt2,U))[:,1]/h2**2))
    return dict(n=n,lam=lam,C=C,ratio=integral/lam,rel=abs(integral/lam/C-1),
                start=start,end=end,D=np.min(D),matrix=np.max(abs(L-alt)))


def convergence(u,v,w,data,step,target):
    # Flux I and one labelled point, computed on the same initial field.
    def flux(u,v,data,phi):
        h,Z,L,*_=jet(u,v,data,phi,.2)
        return mv(L,Z)/h[:,None]**2

    x,y=np.array([.17]),np.array([.12])
    local=disk(x,y,.01)
    F,U,V,p,_,_=local
    J=abs(dot(F,np.cross(U,V)))[0]
    h,_,_,alt,*_=jet(x,y,local,0.,.2)
    predicted=-4*nu*k*k*mv(alt,U)[0]/(h[0]**2*J)
    sums=[]
    direct=[]
    for base in (0.,pi/k):
        I=0.
        G=np.zeros(3)
        for j,c in ((-2,1.),(-1,-8.),(1,8.),(2,-1.)):
            phi=base+j*step
            I+=c*R*(w @ np.cross(data[0],flux(u,v,data,phi))[:,1])
            a,b,_,_=placement(phi,.2)
            # Derivative at fixed x,y, not along the imposed placement.
            ul,vl=(x-b)/a,y*a
            G+=c*flux(ul,vl,disk(ul,vl,.01),phi)[0]
        sums.append(I/(12*step))
        direct.append(G/(12*step))
    obs=(direct[0]-direct[1])/J
    return dict(step=step,I0=sums[0],I1=sums[1],
                flux=max(abs(sums[0]-target),abs(sums[1]+target))/(1+abs(target)),
                local=norm(obs-predicted)/(1+norm(predicted)),magnitude=norm(predicted),
                components=predicted.tolist(),readout=obs.tolist())


def compute():
    d=dict(sample=sample(),moments=[],response=[],test=[])
    for n in sizes:
        u,v,w=grid(n)
        for lam in lams:
            data=disk(u,v,lam)
            for mu in mus:
                d['moments'].append(moments(u,v,w,data,n,lam,mu))
            d['response'].append(response(u,v,w,data,n,lam))
    for step in steps:
        d['test'].append(convergence(u,v,w,data,step,d['response'][-1]['start']))
    return d


def need(x,key):
    if not x:
        raise ValueError(key)


def audit(d):
    q=d['sample']
    need(max(q[x] for x in ('canonical','div','legendre','correct','free'))<2e-11
         and abs(q['jac']-1)<2e-11 and q['scalar']>.1 and q['price']>0 and q['D']>0,'sample')
    m,r,t=d['moments'],d['response'],d['test']
    need((len(m),len(r),len(t))==(27,9,3),'inventory')
    for i,x in enumerate(m[-9:]):
        need(max(x['Q'],abs(x['L']-x['Lu']),abs(x['Lv']),
                 abs(x['J']-x['ref']),abs(x['J']-m[i-18]['J']))<2e-11,'loop')
        if x['mu']:
            need(x['mu']*x['J']>0,'sign')
            if x['lam']==.04:
                need(abs(x['J']/x['ref']-1)<2e-6,'ratio')
        else:
            need(abs(x['J'])<2e-11,'flat')
    for x,g in zip(r[-3:],r[-6:-3]):
        need(x['D']>0 and x['C']<0 and x['matrix']<2e-11
             and abs(x['start']+x['end'])<2e-10,'balance')
        need(max(abs(x[a]-g[a])/(1+abs(x[a])) for a in ('start','C'))<2e-8,'grid')
    a,b=r[-1],r[-2]
    need(a['start']>0 and a['end']<0 and a['rel']<.1
         and (3*a['rel']<b['rel'] or a['rel']<1e-7),'limit')
    for col in ('flux','local'):
        need(t[-1][col]<2e-6 and (3*t[-1][col]<t[-2][col] or t[-1][col]<1e-9),'step')
    return dict(maxQ=max(x['Q'] for x in m[-9:]),
                maxJ=max(abs(x['J']-x['ref']) for x in m[-9:]),
                maxMatrix=max(x['matrix'] for x in r))


def mutations(d):
    for group,key in (('sample','correct'),('moments','J'),('response','end'),('sample','free')):
        x=deepcopy(d)
        if group=='sample':
            x[group][key]=1.
        elif group=='moments':
            x[group][-1][key]*=-1
        else:
            x[group][-1][key]=x[group][-1]['start']
        yield x
