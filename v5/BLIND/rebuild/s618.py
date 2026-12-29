from math import pi, sqrt, acos
from copy import deepcopy
import numpy as np


a,b=.6,.8
p=a/b


def need(x,key):
    if not x:
        raise ValueError(key)


def sim(n,lo=0.,hi=1.):
    w=np.ones(n+1)
    w[1:-1:2]=4.
    w[2:-1:2]=2.
    return np.linspace(lo,hi,n+1), w*((hi-lo)/(3*n))


def fdata(s):
    d=1-s*s
    L=np.zeros_like(s)
    fp=L.copy()
    ok=d>0.
    L[ok]=np.exp(-s[ok]**2/d[ok])
    den=np.hypot(L,s)
    fp[ok]=L[ok]*(1+2*s[ok]**2/d[ok]**2)/den[ok]**2
    return s/den,L/den,fp


def J(t):
    return .5*(t/(np.hypot(1.,t)+t)+np.arcsinh(t))


def prices(R,eps,n):
    m=n//2
    ang=np.arange(m)*(2*pi/m)
    v=(1-np.cos(ang))/R
    # J(1/v) minus its logarithmic part
    Q=np.hypot(1.,v)
    rem=.5*(1/(Q+1)+np.log((1+Q)/2))-.25
    far=4*pi*pi*R/b*(.25+.5*np.log(4*R)+rem.mean()-J(eps))
    mid=acos(.6)
    x,w=sim(m,0.,mid)
    y,v=sim(m,mid,pi)
    inner=4*pi*R/b*(w@J(1.5*R/np.cos(x))+v@J(R/(1-np.cos(y)))-pi*J(eps))
    t,wt=sim(n,2.,3.)
    z,wz=sim(m,-1.,1.)
    chi=np.zeros(n+1)
    chi[0]=1.
    cp=np.zeros_like(chi)
    v=t[1:-1]
    sig=1/(3-v)-1/(v-2)
    q=np.exp(-np.abs(sig))
    chi[1:-1]=np.where(sig<0,1.,q)/(1+q)
    cp[1:-1]=-q/(1+q)**2*(1/(3-v)**2+1/(v-2)**2)
    t=t[:,None]
    X=(t*t-1)/2
    D=X**2+(t*z)**2
    dt=cp[:,None]*np.arctan2(t*z,X)+chi[:,None]*z*(X-t*t)/D
    dz=chi[:,None]*X*t/D
    grad=(dt**2+(1-z*z)*(dz/t)**2)/R**2
    added=2*pi*R**3/b*(wt@(t*t*grad/(1+np.sqrt(1+grad)))@wz)
    return far,inner+added


def c2():
    # F''=-18z+60z³-42z⁵
    z=np.sqrt(np.roots([210,-180,18]))
    return float(np.max(np.abs(-18*z+60*z**3-42*z**5)))


def ring(R0,eps,n):
    s,wt=sim(n)
    L,Y,fp=fdata(s)
    j=wt@(s*Y**2)
    R=sqrt(R0**2+eps**2*j)
    m=n//2
    th=np.arange(m)*(2*pi/m)
    c,h=np.cos(th),np.sin(th)
    u=eps*s[:,None]
    l=L[:,None]
    dl=fp[:,None]/eps
    k=l.copy()
    k[1:]/=u[1:]
    k[0]=1/eps
    X=u*c
    Z=u*h
    d=1+2*X/R
    rho=np.sqrt(d-(Z/R)**2)
    H2=1+dl**2*d+k**2+(dl*k*rho)**2+p**2*(l**2+(l*k)**2)
    # G in the orthonormal (f,theta) frame, meridional columns
    g1=dl*c*rho
    g2=dl*(c*Z/R+h)
    g3=-k*h*rho
    g4=k*(c-h*Z/R)
    minor=g1*g4-g2*g3
    det=1+g1**2+g2**2+g3**2+g4**2+minor**2
    Hcheck=det+p**2*l**2*(1+g3**2+g4**2)
    fee=np.sqrt(Hcheck)-a*p*l**2-b
    wi=4*pi*pi*R*eps*(wt@(u*fee).mean(axis=1))
    far,comp=prices(R,eps,n)
    P0=2*pi*pi*p*R0**2
    P1=4*pi*pi*p*R**2*(wt@((L*Y*fp)*(rho**2).mean(axis=1)))
    # meridional integral d(rho)dz = u / (rho/R) du dtheta
    mer=2*pi*eps*(wt@((u*minor/rho).mean(axis=1)*Y))
    height=4*pi*pi*R*eps**2*j
    return dict(n=n,R0=R0,R=R,eps=eps,j=j,P=P0,P1=P1,W=wi+far,Wc=wi+comp,Wi=wi,
                ratio=wi/(4*pi*pi*R),height=height,dq=-p*height,mer=mer,
                Herr=np.max(np.abs(Hcheck/H2-1)),Dmin=np.min(det**2/Hcheck),
                excess=b*P0-wi-comp,margin=P0-12*c2()*(wi+comp)/b)


def rims(n):
    rows=[]
    R=32.
    for shift,sign,up in [(0,1,1),(0,1,-1),(0,-1,1),(3,1,1)]:
        turns=[]
        steps=[]
        distances=[]
        t=np.arange(n)*2*pi/n
        for r in (.8,1.,1.2):
            for s in (-1.,0.,1.):
                x=R+shift+r*np.cos(t)
                z=r*np.sin(t)
                q=(x*x+z*z+s*s-R**2)/(2*R)+1j*sign*z
                distances.append(np.min(np.abs(q)))
                ang=np.angle(np.roll(q,-1)*np.conj(q))
                steps.append(np.max(np.abs(ang)))
                turns.append(ang.sum()/(2*pi))
        # extension into a single hemisphere fixes which pole receives the count
        rows.append(dict(n=n,shift=shift,phase=sign,up=up,turn=turns[0],
                         north=turns[0] if up>0 else 0.,south=-turns[0] if up<0 else 0.,
                         step=max(steps),dist=min(distances),
                         err=np.max(np.abs(np.array(turns)-(sign if not shift else 0)))))
    return rows


def jets():
    rng=np.random.default_rng(618)
    g=rng.normal(size=(512,2,3))
    g*=np.exp(rng.uniform(-2,1.5,size=(512,1,1)))
    C=np.eye(2)+g @ g.transpose(0,2,1)
    z=rng.normal(size=(512,2))
    z*=np.linspace(.01,.999,512)[:,None]/np.linalg.norm(z,axis=1)[:,None]
    v=(np.linalg.cholesky(C)@z[:,:,None]).reshape(-1,2)
    m=C-v[:,:,None]*v[:,None,:]
    D=np.linalg.det(m)
    root=np.sqrt(D)
    lam=root[:,None,None]*np.linalg.inv(m)
    mom=np.einsum('ijk,ik->ij',lam,v)
    H=np.linalg.det(C)/root
    angle=rng.uniform(-pi,pi,size=512)
    q=np.sum(mom*np.stack([np.cos(angle),np.sin(angle)],axis=1),axis=1)
    w=H-a*q-b
    M=(b*b*(H-1/b)+root-b)[:,None,None]*np.eye(3)-g.transpose(0,2,1)@lam@g
    B=np.cross(g[:,0],g[:,1])
    row=v[:,0,None]*g[:,1]-v[:,1,None]*g[:,0]
    ratio=np.sum(row**2,axis=1)/(np.sum(g*g,axis=(1,2))+np.sum(B*B,axis=1))
    op=np.max(np.abs(np.linalg.eigvalsh(M)),axis=1)
    return dict(count=len(z),Dmin=D.min(),time=ratio.max(),op=np.max(op/(4*w)))


def compute():
    return dict(ring=[ring(R,e,n) for R in [32,4096] for e in [.25,.0625,.015625,1/256]
                      for n in (128,256,512)],rim=rims(64)+rims(128),jets=[jets()],C2=c2())


def delta(x,y):
    need(all(y[k]>0 for k in ("W","Wc","Wi","P1","j")),"positive reference")
    return max(abs(x[k]/y[k]-1) for k in ('W','Wc','Wi','P1','j'))


def audit(d):
    rows=d['ring']
    need(len(rows)==24 and len(d['rim'])==8 and len(d['jets'])==1,'layout')
    ds=[]
    for i,r in enumerate(rows):
        need(r['Dmin']>0 and r['Herr']<1e-10,'canonical')
        if i%3!=2:
            continue
        x=delta(rows[i-2],rows[i-1])
        y=delta(rows[i-1],r)
        ds.append(y)
        need(y<1e-6 and y<max(1e-9,x/3),'convergence')
        need(abs(r['P1']/r['P']-1)<1e-7 and abs(r['mer']-pi)<1e-7,'area')
        need(max(r['Wc'],r['W'])<b*r['P'],'work')
        if r['R0']==4096:
            need(r['margin']>0,'out')
        if r['eps']==1/256:
            need(abs(r['ratio']-1)<.003,'thin')
        if i%12>2:
            need(rows[i-3]['height']>15*r['height'],'height')
    for r in d['rim']:
        k=r['phase'] if not r['shift'] else 0
        need(r['err']<1e-10 and r['dist']>.25 and r['step']<pi/2,'rim')
        need(abs(r['north']-(k if r['up']==1 else 0))<1e-10 and
             abs(r['south']-(-k if r['up']==-1 else 0))<1e-10,'degree')
    j=d['jets'][0]
    need(j['Dmin']>0 and max(j['op'],j['time'])<=1+1e-9,'jet')
    return dict(grid=max(ds),C2=d['C2'],mer=max(abs(r['mer']-pi) for r in rows[2::3]),
                P_error=max(abs(r['P1']/r['P']-1) for r in rows[2::3]))


def mutations(d):
    for k,i,v,t in [('ring',2,'Wc',1e7),('rim',0,'north',-1.),('ring',5,'P1',0.),('jets',0,'time',1.1)]:
        b0=deepcopy(d)
        b0[k][i][v]=t
        yield b0
