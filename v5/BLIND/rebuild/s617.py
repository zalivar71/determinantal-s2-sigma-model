from copy import deepcopy
from math import sqrt,pi,cos,sin
import numpy as np


def need(v, name):
    if not v:
        raise ValueError(name)


def norm(x):
    return float(np.max(np.abs(x)))


def sim(n,h):
    w=np.ones(n+1)
    w[1:-1:2]=4
    w[2:-1:2]=2
    return w*h/3


def bump(r):
    s=1-(r-3)**2
    m=s>0
    f=np.zeros_like(s)
    f[m]=np.exp(1-1/s[m])
    return f


def radial(n,L):
    a,b=.6,.8
    dt=.25/n
    r=np.arange(L*n+1)/n
    vol=4*pi*r*r*sim(L*n,1/n)
    y0=np.stack([r*0,.12*bump(r)])
    x=r/b
    C=np.sinc(x/pi)
    cr=np.zeros_like(r)
    cr[1:]=(np.cos(x[1:])-C[1:])/r[1:]
    crr=-C/b**2
    crr[1:]-=2*cr[1:]/r[1:]
    crr[0]/=3
    dmin=1.
    def derivative(f,odd):
        g=np.empty(len(r)+4)
        g[2:-2]=f
        g[:2]=(-1 if odd else 1)*f[2:0:-1]
        g[-2:]=0
        return n/12*(g[:-4]-8*g[1:-3]+8*g[3:-1]-g[4:])
    def values(t,y):
        Y,dp=y
        p=dp+a/b
        H=np.sqrt((1+p*p)*(1+Y*Y))
        u=H-1/b
        S=-p*Y
        return np.array([vol@u,vol@(u-a*dp),vol@(cos(t)*u*C-sin(t)*S*cr)])
    def rhs(t,y):
        nonlocal dmin
        Y,dp=y
        p=dp+a/b
        R=np.sqrt((1+Y*Y)/(1+p*p))
        dmin=min(dmin,float(np.min(R*R)))
        H=(1+Y*Y)/R
        f=Y/R
        dy=derivative(p*R-a,False)
        dy[0]=0
        dq=derivative(f,True)
        dq[1:]+=2*f[1:]/r[1:]
        dq[0]*=3
        dy[-2:]=0
        dq[-2:]=0
        # contraction from b^2 u I - T, evaluated without differentiating the solution
        mt=b*b*(H-1/b)+R-b
        ctr=-mt*C/b**2-Y*f*crr
        return np.stack([dy,dq]),sin(t)*(vol@ctr)
    y=y0.copy()
    total=0.
    for j in range(4*n):
        t=j*dt
        m,x1=rhs(t,y)
        l,x2=rhs(t+dt/2,y+dt*m/2)
        q,x3=rhs(t+dt/2,y+dt*l/2)
        u,x4=rhs(t+dt,y+dt*q)
        y+=dt/6*(m+2*l+2*q+u)
        total+=dt/6*(x1+2*x2+2*x3+x4)
    start=values(0,y0)
    end=values(1,y)
    de,dw,di=end-start
    return dict(n=n,L=L,energy=float(start[0]),work=float(start[1]),dE=float(de),dW=float(dw),
                I0=float(start[2]),I1=float(end[2]),rhs=float(total),Dmin=dmin,
                gap=float(abs(di-total)),err=norm([de,dw,di-total]))


def cheap(n,L):
    a,b=.6,.8
    r=np.arange(4*n+1)/n
    vol=4*pi*r*r*sim(4*n,1/n)
    f=bump(r)
    f/=vol@f
    dq=-f/L**3
    H=np.sqrt(1+(a/b+dq)**2)
    u=dq*(2*a/b+dq)/(H+1/b)
    w=b*b*dq*dq/(H+1/b+a*dq)
    e=L**3*(vol@u)
    cost=L**3*(vol@w)
    return dict(n=n,L=L,E=float(e),W=float(cost),scaled=float(cost*L**3),
                goal=float(.5*b**3*(vol@(f*f))))


def directions():
    u=np.arange(256)+.5
    az=pi*(3-sqrt(5))*u
    z=u/128-1
    r=np.sqrt(1-z*z)
    ns=np.stack([r*np.cos(az),r*np.sin(az),z],axis=1)
    b=.8
    vs=np.array([[0,0,0],[.32,0,0],[0,-.4,0],[0,0,.48]])
    Es=np.arange(1.,5.)
    d=1-ns @ vs.T/b
    num=(b*b-(ns @ vs.T)**2)*Es
    target=b*b*sum(Es)+b*ns@(Es@vs)
    fail=.1*(ns[:,0]**2-ns[:,1]**2)*(1/d[:,0]-1/d[:,1])
    rows=[]
    for n in (512,1024,2048):
        s=np.linspace(0,2.5,n+1)
        vals=np.zeros_like(d)
        # f'' = -36 z (1-z^2)^5 + 120 z^3 (1-z^2)^4
        for group in range(4):
            z=d[:,group,None]*s
            h=np.maximum(0,1-z*z)
            vals[:,group]=(-36*z*h**5+120*z**3*h**4)@sim(n,2.5/n)
        rows.append(dict(n=n,err=norm((num*vals).sum(axis=1)+target),wrong=norm(fail)))
    ranks=[]
    x,y,z=ns.T
    quad=np.column_stack([x*x,y*y,z*z,2*x*y,2*y*z,2*z*x])
    for xi in (0.,.4,1.):
        for merged in (False,True):
            delta=d.copy()
            if merged:
                delta[:,3]=delta[:,1]
            mat=np.hstack([quad*col[:,None]**(-1-1j*xi) for col in delta.T])
            sv=np.linalg.svd(mat,compute_uv=False)
            ranks.append(dict(xi=xi,merged=int(merged),rank=int(np.sum(sv>1e-10*sv[0])),
                              ratio=float(sv[-1]/sv[0])))
    return rows,ranks


def jets():
    rng=np.random.default_rng(617)
    rows=[]
    for a in [.6,sqrt(2/3),.9]:
        b=sqrt(1-a*a)
        n=512
        g=rng.normal(size=(n,2,3))
        p=rng.normal(size=(n,2))
        if a==.9:
            g[0]=0
            g[0,0,0]=sqrt(1/(sqrt(3)*b)-1)
            p[0]=[sqrt(sqrt(3)/b-1),0]
        C=np.eye(2)+g @ g.transpose(0,2,1)
        B=np.cross(g[:,0],g[:,1])
        S=-np.einsum('ijk,ij->ik',g,p)
        H=np.sqrt(np.linalg.det(C)+np.einsum('ij,ijk,ik->i',p,C,p))
        R=np.linalg.det(C)/H
        v=np.einsum('ijk,ik->ij',C,p)/H[:,None]
        lam=R[:,None,None]*np.linalg.inv(C-v[:,:,None]*v[:,None,:])
        U=g.transpose(0,2,1)@lam@g
        M=(b*b*(H-1/b)+R-b)[:,None,None]*np.eye(3)-U
        X=np.sum(g*g,axis=(1,2))/H
        Y=np.sum(B*B,axis=1)/H
        Z=np.sum(S*S,axis=1)/H
        dc=(b*H-1)**2/H
        trace=np.trace(M,axis1=1,axis2=2)
        lam0=min(.5,3*b*b-1)
        w=H-a*p[:,0]-b
        test=trace-lam0*np.trace(U,axis1=1,axis2=2)
        rows.append(dict(a=a,count=n,mintrace=float(trace.min()),maxtrace=float(trace.max()),
                         low=float(test.min()),err=max(norm(trace-3*dc-2*X-Y+Z),
                         norm(2*w-(dc+X+Y+Z+((a*H-p[:,0])**2+p[:,1]**2)/H)))))
    return rows


def edge(scale):
    a,b=.6,.8
    p=scale*np.array([.78,-.31])
    g=scale*np.array([[.26,.53,.74],[-.46,.11,.5]])
    y=.32*scale
    K=np.array([sqrt(1-y*y),0.])
    P=p+(a/b)*np.array([1.,0.])
    C=np.eye(2)+g @ g.T
    H=sqrt(np.linalg.det(C)+P@C@P)
    V=C@P/H
    R=np.linalg.det(C)/H
    lam=R*np.linalg.inv(C-np.outer(V,V))
    w=H-a*K@P-b
    F=-g[:,0]@(P-a*lam@K)
    M=b*b*(H-1/b)+R-b-g[:,0]@lam@g[:,0]
    approx=(b*b*p[0]+g[0,0])**2+g[0,1:]@g[0,1:]+b*b*((p[1]+g[1,0])**2+g[1,1:]@g[1,1:])+a*a*y*y
    pred=a*a/b*((b*b*p[0])**2-g[0,0]**2)+b*np.sum(g[:,1:]**2)
    return dict(scale=scale,flux=float(2*(b*w-F)),tensor=float(M),
                err=norm([2*(b*w-F)-approx,M-pred]))


def compute():
    angles,ranks=directions()
    return dict(radial=[radial(n,L) for L in (7,9) for n in (32,64,128)],
                cheap=[cheap(n,L) for n in (128,256) for L in (1,2,4,8)],
                angles=angles,ranks=ranks,jets=jets(),edge=[edge(h) for h in (.04,.02,.01)])


def audit(d):
    need([len(d[k]) for k in ('radial','cheap','angles','ranks','jets','edge')]==[6,8,3,6,3,3],'layout')
    for key,factor,floor in [('radial',4,1e-9),('angles',5,1e-10),('edge',5,1e-11)]:
        for i,r in enumerate(d[key]):
            if i%3:
                need(r['err']<max(floor,d[key][i-1]['err']/factor),'order '+key)
    for r in d['radial']:
        need(r['Dmin']>0 and min(abs(r['rhs']),abs(r['I1']))>1e-4 and
             abs(r['I1']-r['I0']-r['rhs'])==r['gap'],'balance')
        if r['n']==128:
            need(max(r['gap'],r['err'])<1e-5,'radial')
    gap=norm([d['radial'][2][f]-d['radial'][5][f] for f in ('dE','dW','I1','rhs')])
    need(gap<1e-5,'radius')
    for i,r in enumerate(d['cheap']):
        need(abs(r['E']+.6-r['W'])<1e-9 and abs(r['E'])>.5 and
             max(abs(r[f]-d['cheap'][i%4][f]) for f in ('E','W'))<1e-9,'tail')
        if r['L']==8:
            need(abs(r['scaled']/r['goal']-1)<.001,'price')
    need(d['angles'][-1]['err']<1e-8 and min(r['wrong'] for r in d['angles'])>.01,'shift')
    for r in d['ranks']:
        if r['xi']:
            need((r['rank']==24)==(r['merged']==0),'rank')
    for i,r in enumerate(d['jets']):
        need(r['err']<1e-10,'jet')
        if i<2:
            need(r['low']>=-1e-10,'positive')
        else:
            need(r['mintrace']<0<r['maxtrace'],'change')
    return dict(radius=gap,terminal=d['radial'][5]['I1'],angular=d['angles'][-1]['err'],
                cost=d['cheap'][-1]['W'])


def mutations(d):
    for k,i,name,v in [('radial',2,'I1',0.),('ranks',2,'rank',18),
                       ('cheap',6,'W',1.),('jets',2,'mintrace',0.)]:
        b=deepcopy(d)
        b[k][i][name]=v
        yield b
