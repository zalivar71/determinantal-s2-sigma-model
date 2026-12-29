from math import sqrt, pi
from copy import deepcopy
import numpy as np
from scipy.special import roots_legendre, expit


def need(v,key):
    if not v:
        raise ValueError(key)


def norm(x):
    return float(np.max(np.abs(x)))


def jets():
    rng=np.random.default_rng(619)
    err=peak=motion=0.
    low=high=clo=chi=0.
    dmin=1e10
    for i in range(513):
        a=rng.uniform(.12,.94)
        b=sqrt(1-a*a)
        n=rng.uniform(-1,1)
        G=rng.normal(size=(2,3))*10**rng.uniform(-1.5,1.5)
        p=rng.normal(size=2)*10**rng.uniform(-1.5,1.5)
        if i==512:
            n=0.
            G[:]=0.
            G[0,2]=-b/a
        K=np.array([sqrt(1-n*n),0.])
        C=np.eye(2)+G @ G.T
        Z=G[:,2]
        X=G[:,:2]
        B=np.cross(G[0],G[1])
        S=-G.T@p
        H=sqrt(np.linalg.det(C)+p@C@p)
        V=C@p/H
        D=np.linalg.det(C-np.outer(V,V))
        dmin=min(dmin,D)
        Lam=(np.linalg.det(C)*np.linalg.inv(C)+np.outer(p,p))/H
        J=-G.T@Lam@(V-a*K)
        w=H-a*K@p-b
        c=b+a*K@Z
        clo=min(clo,c)
        chi=max(chi,c)
        r=w-b*S[-1]-a*K@Z
        d=b*H-1-S[-1]
        sq=lambda v: np.sum(v*v)
        w2=(b*H-1)**2+sq(p-a*H*K)+a*a*H**2*n**2+sq(G)+sq(B)+sq(S)
        r2=d*d+sq(p+Z-a*H*K)+a*a*H**2*n**2+sq(X)+sq(B)+sq(S[:2])
        A=a*K@(np.linalg.det(C)*np.linalg.inv(C)-np.eye(2))@Z
        dif=J-np.array([0,0,b*w])
        low=min(low,dif[-1])
        high=max(high,dif[-1])
        con=V-a*K+b*Z
        motion=max(motion,H*con @ np.linalg.solve(C,con)/(2*r))
        peak=max(peak,sq(dif)/(256*w*r),abs(dif[-1]+w*d/H)/(2*r),r/(2*w))
        err=max(err,abs(H*sqrt(D)-np.linalg.det(C))/max(1.,np.linalg.det(C)),
                abs(H-sqrt(D)-V@p)/H,abs(2*H*w-w2)/max(1,w2),
                abs(2*H*r-r2)/max(1,r2),abs(H*dif[-1]+w*d+r-A)/max(1,H*w))
    return dict(count=513,Dmin=dmin,err=err,ratio=peak,motion=motion,
                low=low,high=high,cmin=clo,cmax=chi)


def quadrature(edges,m):
    x,w=roots_legendre(m)
    pairs=[((v+u+(v-u)*x)/2,(v-u)*w/2) for u,v in zip(edges,edges[1:])]
    return (np.concatenate(q) for q in zip(*pairs))


def off(x,left,right):
    u=np.clip((x-left)/(right-left),1e-10,1-1e-10)
    q=1/u-1/(1-u)
    return expit(q),-expit(q)*expit(-q)*(1/u**2+1/(1-u)**2)/(right-left)


def pulse(m,lam):
    a,b=.6,.8
    L=256.
    x,wx=quadrature([0,1,2,8],m)
    y,wy=quadrature([0,.5,1,2],m)
    y=y[:,None]
    area=2*pi*L*L*wy[:,None]*y
    wt=area*2*lam*wx
    def vol(t):
        return float(np.sum(wt*t))
    f,fx=off(x,2,8)
    q,qx=off(x,1,2)
    u,uy=off(y,1,2)
    v,vy=off(y,.5,1)
    g=.5*(f+x*fx)*u
    h=.2*q*v
    j=.2*qx*v
    n=lam*h
    k=np.sqrt(1-n*n)
    z1=k*g
    z2=j/k
    x1=lam*k*.5*x*f*uy/L
    x2=lam*.2*q*vy/(k*L)
    zz=z1*z1+z2*z2
    xx=x1*x1+x2*x2
    zx=z1*x2-x1*z2
    det=1+zz+xx+zx*zx
    c=b+a*k*z1
    t1=a*z1+b*k
    t2=a*z2
    extra=a*a*n*n*(1+zz)+n*n*xx+(k*x1)**2+(t1*x2-t2*x1)**2
    root=np.sqrt(c*c+extra)
    L1=a*k-b*z1
    L2=-b*z2
    po1=((1+z2*z2+x2*x2)*L1-(z1*z2+x1*x2)*L2)/root
    po2=((1+z1*z1+x1*x1)*L2-(z1*z2+x1*x2)*L1)/root
    H0=det/root
    r0=extra/(root+c)
    Az=a*zx*k*x2
    d0=(b*xx+Az-r0)/root
    P=vol(-po1*z1-po2*z2+a*g/b)
    line=-2*lam*((g*n*n)@wx)
    results=[]
    for sign in (-1,0,1):
        fac=sign*.01*lam*(h/.2)**2*H0/(1+zz+xx)
        p1=fac*t1
        p2=fac*t2
        q1=po1+p1
        q2=po2+p2
        sz=-q1*z1-q2*z2
        sx=-q1*x1-q2*x2
        ds=P/vol(sz+a*g/b)
        detp=1+zz+(xx+zx*zx)/ds
        H=np.sqrt(detp+q1*q1+q2*q2+sz*sz+sx*sx/ds)
        dl=L1*p1+L2*p2
        corr=p1*p1+p2*p2+(z1*p1+z2*p2)**2+(x1*p1+x2*p2)**2-dl*dl
        corr+=(1/ds-1)*(xx+zx*zx+sx*sx)
        dr=corr/(H+H0+dl)
        r=r0+dr
        d=d0+b*dr+(b*L1+z1)*p1+(b*L2+z2)*p2
        w=H-a*k*q1-b
        diff=(-w*d-r+Az/ds)/H
        Jz=sz+a*k*((z1+zx*x2/ds)-q1*sz)/H
        direct=Jz-b*w
        rd=w-b*sz-a*k*z1
        dd=b*H-1-sz
        point=max(norm(d-dd),norm(r-rd),norm(diff-direct))
        price=ds*vol(r-a*n*n*g)
        flow=ds*vol(diff)
        bulk=max(abs(ds*vol(w-b*sz-a*g)-price),abs(ds*vol(direct)-flow))/(lam**3*L**2)
        W=b*P+price
        R=ds*vol(r)
        F1=float(ds*np.sum(area[:,0]*np.abs(line)))
        F2=sqrt(ds*np.sum(area[:,0]*line**2))
        old=F1/(W*R+(W*R)**.3*F2**.8)
        new=F1/(F2**2+(W*R)**.375*sqrt(F2))
        results.append(dict(m=m,lam=lam,sign=sign,P=P,W=W,R=R,F1=F1,F2=F2,
                           area_scale=ds,Dmin=np.min((detp/H)**2),offset=price,flow=flow,
                           gain=-price/P**3,old=old,new=new,point=point,bulk=bulk,
                           Perr=abs(ds*vol(sz+a*g/b)/P-1)))
    offset=max(results[0]['offset'],results[2]['offset'])
    for row in results:
        top=offset if row['sign'] else row['offset']
        row['target_offset']=top
        row['extra']=top-row['offset']
        row['speed_coeff']=(row['flow']-b*row['extra'])/((b*P+top)*lam)
    return results


def radial(n):
    a,b=.6,.8
    m=5*n//4
    r=np.arange(m+1)[:,None]/n
    z=np.arange(-m,m+1)[None,:]/n
    def bump(v):
        y=np.zeros_like(v)
        ii=v>0
        y[ii]=np.exp(1-1/v[ii])
        return y
    f=bump(1-r*r-z*z)
    phi=.3*z*f
    h=.2*f
    k=np.sqrt(1-h*h)
    dot=lambda x,y:np.sum(x*y,axis=-1)
    mul=lambda x,y:x[...,None]*y
    N=np.stack([k*np.cos(phi),k*np.sin(phi),h],axis=-1)
    e=np.stack([-np.sin(phi),np.cos(phi),np.zeros_like(phi)],axis=-1)
    K=mul(k,e)
    p=mul(a/b+.14*f,e)+mul(.1*z*f,np.cross(N,e))
    def der(v,axis,odd=False):
        y=np.moveaxis(v,axis,0)
        q=np.concatenate([(-1 if odd else 1)*y[2:0:-1],y, y[-3:-1][::-1]])
        d=n/12*(q[:-4]-8*q[1:-3]+8*q[3:-1]-q[4:])
        return np.moveaxis(d,0,axis)
    X=der(N,0)
    Z=der(N,1)
    rx=dot(p,X)
    rz=dot(p,Z)
    cross=np.cross(X,Z)
    H=np.sqrt(1+dot(X,X)+dot(Z,Z)+dot(cross,cross)+dot(p,p)+rx*rx+rz*rz)
    V=mul(1/H,p+mul(rx,X)+mul(rz,Z))
    # adjugate on tangent vectors via Gram products
    LX=mul(1/H,mul(1+dot(Z,Z),X)-mul(dot(X,Z),Z)+mul(rx,p))
    LZ=mul(1/H,mul(1+dot(X,X),Z)-mul(dot(X,Z),X)+mul(rz,p))
    div=der(LX,0,True)
    div[1:]+=LX[1:]/r[1:,:,None]
    div[0]*=2
    div+=der(LZ,1)
    pt=div+mul(dot(X,LX)+dot(Z,LZ)-dot(p,V),N)
    wt=dot(V,pt)+dot(LX,der(V,0))+dot(LZ,der(V,1))
    wt-=a*(dot(np.cross(np.array([0.,0.,1.]),V),p)+dot(K,pt))
    J=-rz+a*dot(K,LZ)
    def sim(l):
        w=np.ones(l+1)
        w[1:-1:2]=4.
        w[2:-1:2]=2.
        return w/(3*n)
    weights=2*pi*r*sim(m)[:,None]*sim(2*m)[None,:]
    first=np.sum(weights*z*wt)
    flux=np.sum(weights*J)
    return dict(n=n,first=first,flux=flux,err=abs(first-flux),dW=np.sum(weights*wt))


def compute():
    return dict(jets=[jets()],pulse=[r for m in (48,96,144)
                      for lam in (.02,.01,2.**-32,2.**-33,2.**-34) for r in pulse(m,lam)],
                radial=[radial(n) for n in (32,64,128)])


def grid(x,y):
    names=['P','gain','F1','R']
    if y['sign'] and y['lam']<1e-6:
        names.append('speed_coeff')
    return max(abs(x[k]/y[k]-1) for k in names)


def audit(d):
    need(len(d['jets'])==1 and len(d['pulse'])==45 and len(d['radial'])==3,'layout')
    j=d['jets'][0]
    need(j['err']<1e-8 and j['Dmin']>0 and max(j['motion'],j['ratio'])<1+1e-8
         and j['low']<0<j['high'] and j['cmin']<0<j['cmax'],'jets')
    rows=d['pulse']
    g1=max(grid(x,y) for x,y in zip(rows[:15],rows[15:30]))
    g2=max(grid(x,y) for x,y in zip(rows[15:30],rows[30:]))
    need(g2<1e-5 and g2<max(g1/3,1e-9),'grid')
    for i,x in enumerate(rows[30:]):
        need(x['Dmin']>0 and x['Perr']<1e-12 and x['gain']>0 and x['offset']<0,'price')
        if i<6:
            need(x['point']<1e-10 and x['bulk']<1e-6,'direct')
        else:
            need(x['P']<.1,'small')
            if x['sign']:
                need(-x['sign']*x['speed_coeff']>1e-7,'velocity')
            if i>=9:
                prev=rows[30+i-3]
                need(x['old']>1.3*prev['old'],'holder')
            if i>=12:
                for key in ['gain','new']+(['speed_coeff'] if x['sign'] else []):
                    need(abs(x[key]/prev[key]-1)<1e-5,'asymptotic')
    rad=d['radial']
    need(rad[-1]['err']<min(1e-5,max(rad[0]['err']/8,1e-10)) and abs(rad[-1]['flux'])>1e-4,'derivative')
    return dict(coarse=g1,fine=g2,point=max(r['point'] for r in rows),
                bulk=max(r['bulk'] for r in rows if r['lam']>.001),center=rad[-1]['err'])


def mutations(d):
    for k,i,v,t in [('pulse',36,'speed_coeff',-1.),('pulse',30,'offset',1.),('jets',0,'ratio',2.),('radial',2,'err',1.)]:
        b0=deepcopy(d)
        b0[k][i][v]=t
        yield b0
