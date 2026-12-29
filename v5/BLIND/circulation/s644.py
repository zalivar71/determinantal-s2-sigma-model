from copy import deepcopy
import numpy as np
from numpy.polynomial.legendre import leggauss

pi=np.pi
s=.4
b=.8


def step(x):
    v=np.clip(x,1e-4,1-1e-4)
    return np.where(x<=0,0.,np.where(x>=1,1.,1/(1+np.exp(np.clip(1/v-1/(1-v),-600,600)))))


def period(x,y,fold):
    p=1+(x**3-3*s*s*x)/3
    if fold:
        return p
    a=1+.02*x
    v=a+(p-a)*step((abs(x)-.8)/.15)
    return v+(p-v)*step((abs(y)-2)/.5)


def dot(a,b):
    return np.sum(a*b,axis=-1)


def triangle(a,b,c):
    return 2*np.arctan2(dot(a,np.cross(b,c)),1+dot(a,b)+dot(b,c)+dot(c,a))


def disk(n,t,fold):
    x=np.linspace(-1.,1.,n+1)
    y=x[None,:]*pi
    g=pi*t/(2*period(x[:,None],y,fold))
    N=np.stack([np.cos(g)+0*y,np.sin(g)*np.cos(y),-np.sin(g)*np.sin(y)],axis=-1)
    a,b0,c,d=N[:-1,:-1],N[1:,:-1],N[1:,1:],N[:-1,1:]
    area=np.sum(triangle(a,b0,c)+triangle(a,c,d))/(4*pi)
    edge=np.concatenate([N[:-1,0],N[-1,:-1],N[:0:-1,-1],N[0,:0:-1]])
    z=edge[:,0]+1j*edge[:,1]
    u=edge[:,2]
    phase=np.angle(np.roll(z,-1)*np.conj(z))
    m=phase.sum()/(2*pi)
    value=area+np.sum((u+np.roll(u,-1))*.5*phase)/(4*pi)
    f=period(x,pi/2,fold)-t
    sel=((f[:-1]<0)&(f[1:]>=0))|((f[:-1]>0)&(f[1:]<=0))
    signs=''.join('+' if i>0 else '-' for i in np.diff(f)[sel])
    return dict(n=n,t=t,kind='fold' if fold else 'plain',
                target=(np.cos(g[-1,0])-np.cos(g[0,0]))/2,area=area,
                north=value+m/2,south=value-m/2,m=m,gap=np.min(abs(z)),signs=signs,
                order=period(-s,pi/2,fold)-period(s,pi/2,fold)),edge


def disks(n):
    rows=[]
    for t in (.9,1.,1.1):
        p,ep=disk(n,t,False)
        f,ef=disk(n,t,True)
        p['edge']=f['edge']=np.max(abs(ep-ef))
        rows.extend([p,f])
    return rows


def wake(n,h):
    c,w=leggauss(n)
    r=(1+c)*.5
    dr=w*.5
    G=np.exp(-1/(1-r*r))
    M=4*pi*(dr@(r*r*G))
    q=np.r_[-r,r][:,None]
    dq=np.tile(dr,2)[:,None]
    wp=-q*np.tile(G,2)[:,None]/2
    z=.4
    tau=8.
    rho=1.5
    cn=c[None,:]
    mid=(r[:,None]+1)/2+(1-r[:,None])*cn/2
    w0=np.tile((1-r)/4*((mid*np.exp(-1/(1-mid*mid)))@w),2)[:,None]
    weight=dq*w[None,:]*.5

    def integral(t,x,original=False):
        R=np.hypot(x,z)
        A=(cn**2*z*z+(1-cn**2)*x*x/2)/(R*R)
        dA=x*((1-cn**2)-2*A)/(R*R)
        d=t-q
        den=d-R*cn
        if original:
            radius=(d*d-R*R)/(2*den)
            return np.sum(weight*A*(wp+w0/radius)**2/den)
        factor=weight*wp*wp
        U=-np.sum(factor*A/den**2)
        Ut=2*np.sum(factor*A/den**3)
        Ux=-np.sum(factor*(dA/den**2+2*A*cn*x/R/den**3))
        return U,Ut,Ux

    def root(target):
        low,high=rho-.1,rho+.1
        for _ in range(52):
            x=(low+high)*.5
            if integral(tau,x)[0]>target:
                low=x
            else:
                high=x
        return (low+high)*.5

    U,Ut,Ux=integral(tau,rho)
    alt=(integral(tau+h,rho,True)-integral(tau-h,rho,True))/(2*h)
    diff=(integral(tau,rho+h)[0]-integral(tau,rho-h)[0])/(2*h)
    dy=h*abs(Ux)
    fixed=b*(root(U-dy)-root(U+dy))/(2*dy)
    R=np.hypot(rho,z)
    case=dict(n=n,h=h,U=U,alt=alt,Ut=Ut,Ux=Ux,diff=diff,speed=-b*Ut/Ux,
              lab=-b/Ux,lab_alt=fixed,min_radius=(tau-1-R)/2,obs=R)
    series=[]
    radius=r[:,None]
    arg=tau*tau-R*R-radius**2+2*R*radius*cn
    dG=-2*r*G/(1-r*r)**2
    for mu in (.1,.05,.025):
        term=-mu**2/(8*pi)*np.ones_like(arg)
        # The constant term cancels under integration of the odd derivative.
        kernel=np.zeros_like(arg)
        for j in range(12):
            term=term*(-mu*mu*arg)/(4*(j+1)*(j+2))
            kernel+=term
        value=2*pi*z/R*((dr*r*r*dG)@((kernel*cn)@w))
        lead=-mu**4*M*z/(32*pi)
        series.append(dict(n=n,mu=mu,v=value,lead=lead,ratio=value/lead))
    return case,series


def compute():
    samples=[]
    for i,n in enumerate((32,64,128)):
        case,tail=wake(n,.001/2**i)
        samples.append(dict(wake=case,tail=tail,disks=disks(2*n)))
    return dict(samples=samples)


def need(x,key):
    if not x:
        raise ValueError(key)


def rel(x,y):
    return abs(x/y-1)


def audit(d):
    grids=d['samples']
    need(len(grids)==3,'coverage')
    rows=[]
    for i,g in enumerate(grids):
        D,H,V=g['disks'],g['wake'],g['tail']
        need(len(D)==6 and len(V)==3,'cases')
        for q in D:
            f=q['kind']=='fold'
            need(q['signs']==('+-+' if f and q['t']==1 else '+'),'roots')
            need((1 if f else -1)*q['order']>0,'order')
            need(q['gap']>.05 and abs(q['m'])<1e-10 and q['edge']<1e-12,'edge')
        err=max(max(abs(q['area']-q['target']),abs(q['north']-1),abs(q['south']-1)) for q in D)
        need(H['speed']>1 and H['lab']>0 and H['Ux']<0<H['Ut'] and H['min_radius']>H['obs'],'level')
        check=max(rel(H[k],H[l]) for k,l in [('alt','U'),('diff','Ux'),('lab_alt','lab')])
        change=field=tail=0.
        if i:
            old=grids[i-1]
            change=max(abs(q[k]-p[k]) for q,p in zip(D,old['disks']) for k in ('area','north','south'))
            field=max(rel(H[k],old['wake'][k]) for k in ('U','Ux','Ut','speed','lab'))
            tail=max(abs(q['ratio']-p['ratio']) for q,p in zip(V,old['tail']))
        rows.append(dict(n=H['n'],err=err,change=change,check=check,field=field,tail=tail))
    need(max(err,change)<.003,'degrees')
    need(max(check,field)<1e-5,'wake')
    a0,a1,a2=[abs(q['ratio']-1) for q in V]
    need(a2<.01 and 2*a2<a1 and 2*a1<a0 and tail<1e-6,'tail')
    return dict(rows=rows)


def mutations(d):
    for i in range(4):
        bad=deepcopy(d)
        g=bad['samples'][-1]
        if i==0:
            g['disks'][0]['north']=0.
        if i==1:
            g['disks'][1]['order']*=-1
        if i==2:
            g['wake']['speed']*=-1
        if i==3:
            g['tail'][2]['ratio']*=2
        yield bad
