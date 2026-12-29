from math import sqrt, sin, cos, pi, erf
from copy import deepcopy
import numpy as np

a,b=.6,.8
u,j,e,l=1.,.4,.5,.3
T=2*pi/a
k=4.
om=b*k
Om=sqrt(a*a+om*om)
gap=Om-om
phase=gap*T/2
base=(om**2+b*b*k*k)/(4*b**3)+(Om**2+b*b*k*k+a*a)/(4*b)


def need(x,key):
    if not x:
        raise ValueError(key)


def run(kind,R,n,steps):
    fast=kind=='beat'
    end=R/b if kind=='crossing' else T
    dt=end/steps
    x=np.arange(n)*2*pi/n
    wave=k if fast else 1./R
    freq=np.fft.fftfreq(n,1./n)
    freq[n//2]=0
    Dr=wave*np.fft.ifft(1j*freq[:,None]*np.fft.fft(np.eye(n),axis=0),axis=0).real
    d=R**-1.5
    if fast:
        h=R**-1.25
        f=h*np.cos(x+phase)
        ft=h*Om*np.sin(x+phase)
        grad=-d*b*j/a-h*k*np.sin(x)
        rate=a+d*b**3*u/a+h*om*np.sin(x)
        wt=np.ones(n)/n
    else:
        f=d*e*np.sin(x)/a
        ft=d*l*np.sin(x)
        grad=-d*b*j*np.cos(x)/a
        rate=a+d*b**3*u*np.cos(x)/a
        wt=2*np.cos(x)/n

    # Start with V, G in an orthonormal tangent frame, then form Pi.
    C=np.cos(f)
    fr=Dr@f
    G=np.stack([fr,C*grad],axis=1)
    V=np.stack([ft,C*rate],axis=1)
    mat=np.eye(2)+G[:,:,None]*G[:,None,:]-V[:,:,None]*V[:,None,:]
    Pi=np.sqrt(np.linalg.det(mat))[:,None]*np.linalg.solve(mat,V[:,:,None])[:,:,0]
    state=np.stack([f,grad,Pi[:,0],Pi[:,1]*C])

    def rhs(y):
        f,g,p,q=y
        c=np.cos(f)
        fr=Dr@f
        s=p*fr+q*g
        inv=1/np.sqrt(1+fr*fr+(c*g)**2+p*p+(q/c)**2+s*s)
        return np.array([(p+s*fr)*inv,
                         Dr@((q/(c*c)+s*g)*inv),
                         Dr@((fr+s*p)*inv)+np.sin(f)*(c*g*g-q*q/c**3)*inv,
                         Dr@((c*c*g+s*q)*inv)])

    rows=[]
    dmin=cmin=floor=float('inf')
    drift=check=0.
    for i in range(steps+1):
        f,g,p,q=state
        c=np.cos(f)
        fr=Dr@f
        s=p*fr+q*g
        H=np.sqrt(1+fr*fr+(c*g)**2+p*p+(q/c)**2+s*s)
        tau=(p+s*fr)/H
        angle=(q/(c*c)+s*g)/H
        E=c*(angle*fr-g*tau)
        cmin=min(cmin,min(c))
        dmin=min(dmin,min(((1+fr*fr+(c*g)**2)/H)**2))
        if fast:
            floor=min(floor,(wt@E)*R**2.5)
        sums=np.array([H.mean(),-s.mean(),q.mean()])
        if i==0:
            start=sums.copy()
            density=(H-a*q-b).mean()*R**(2.5 if fast else 3.)
        drift=max(drift,max(abs(sums-start)))
        if i%(steps//32)==0:
            # Local target rotation by -phi; G and V remain laboratory derivatives.
            sf=np.sin(f)
            N=np.column_stack([c,np.zeros(n),sf])
            Nr=np.column_stack([-sf*fr,c*g,c*fr])
            Nt=np.column_stack([-sf*tau,c*angle,c*tau])
            area=np.sum(N*np.cross(Nt,Nr),axis=1)
            metric=np.empty((n,2,2))
            metric[:,0,0]=-1+(Nt*Nt).sum(axis=1)
            metric[:,1,1]=1+(Nr*Nr).sum(axis=1)
            metric[:,0,1]=metric[:,1,0]=(Nt*Nr).sum(axis=1)
            row=np.sqrt(-np.linalg.det(metric))[:,None]*np.linalg.inv(metric)[:,0,:]
            check=max(check,max(abs(row[:,0]+H)),max(abs(row[:,1]-s)),max(abs(E-area)))
            obs=np.array([wt@(-row[:,0]-1/b)/d,-wt@row[:,1]/d,wt@area*R**2.5])
            t=i*dt
            pred=np.array([u,j,.5*k*gap*cos(gap*t-phase)]) if fast else np.array(
                [u*cos(b*t/R), j*cos(b*t/R),e*cos(a*t)+l*sin(a*t)])
            rows.append(dict(t=t,obs=obs.tolist(),pred=pred.tolist(),error=abs(obs-pred).tolist()))
        if i<steps:
            k1=rhs(state)
            k2=rhs(state+.5*dt*k1)
            k3=rhs(state+.5*dt*k2)
            k4=rhs(state+dt*k3)
            state=state+dt/6*(k1+2*k2+2*k3+k4)
    err=np.max([s['error'] for s in rows],axis=0)
    vals=np.array([s['obs'] for s in rows])
    return dict(kind=kind,R=R,n=n,steps=steps,Dmin=dmin,cmin=cmin,drift=drift,check=check,
                w=density,lo=floor if fast else min(vals[:,2]),hi=max(vals[:,2]),
                dh=err[0],ds=err[1],de=err[2],err=max(err),readings=rows)


def window(n,L):
    x,w=np.polynomial.legendre.leggauss(n)
    r=L*(x+1)/2
    rho=np.exp(-r*r)/pi**1.5
    p=(np.array([erf(h) for h in r])-2*r*np.exp(-r*r)/sqrt(pi))/(4*pi*r**3)
    wt=4*pi*r*r*(L/2)*w
    C=wt@(rho**2)
    D=wt@((2*r*rho)**2)/3
    M=wt@((rho-2*p)**2+2*p*p)/3
    tail=1/(6*pi*L**3)
    ref=(2*pi)**-1.5
    return dict(n=n,L=L,C=C,D=D,M=M,tail=tail,raw=abs(M-ref/3),
                error=max(abs(C-ref),abs(D-ref),abs(M+tail-ref/3)))


def compute():
    rows=[]
    for kind,radii in [('slow',(32,128,512)),('beat',(128,512,2048)),('crossing',(128,))]:
        for R in radii:
            for n,steps in [(16,512),(24,1024)]:
                rows.append(run(kind,R,n,steps*(4 if kind=='crossing' else 1)))
    return dict(runs=rows,windows=[window(n,L) for n in (48,96) for L in (5,10,20)],base=base)


def audit(d):
    rows,windows=d['runs'],d['windows']
    need(len(rows)==14 and len(windows)==6,'size')
    grid=0.
    for i in range(0,len(rows),2):
        for x,y in zip(rows[i]['readings'],rows[i+1]['readings']):
            grid=max(grid,max(abs(np.array(x['obs'])-y['obs'])))
    need(grid<1e-3,'grid')
    for s in rows:
        need(len(s['readings'])==33 and min(s['Dmin'],s['cmin'])>0,'regular')
        need(s['drift']<1e-8 and s['check']<1e-11,'balances')
        if s['kind']=='beat':
            need(s['lo']>0,'beat sign')
        elif s['kind']=='slow':
            need(s['lo']<0<s['hi'] and min(min(r['obs'][:2]) for r in s['readings'])>0,'slow signs')
        else:
            need(s['err']<.1,'long')
    for i in (5,11):
        need(rows[i]['err']<.05 and 3*rows[i]['err']<rows[i-4]['err'],'asymptotics')
    need(rows[11]['de']<.005 and abs(rows[11]['w']-d['base'])<.1,'leading')
    for i in (1,4):
        need(max(windows[i]['error'],windows[i+1]['error'])<1e-8,'price')
        need(abs(windows[i]['raw']/windows[i+1]['raw']-8)<.01,'tail')
    return dict(grid=grid,drift=max(s['drift'] for s in rows),check=max(s['check'] for s in rows),
                limit=d['base'],difference=abs(rows[11]['w']-d['base']))


def mutations(d):
    for group,i,key in [('runs',0,'drift'),('runs',13,'err'),('runs',11,'de'),('windows',1,'error')]:
        bad=deepcopy(d)
        bad[group][i][key]+=1
        yield bad
    bad=deepcopy(d)
    bad['runs'][10]['lo']=-1.
    yield bad
