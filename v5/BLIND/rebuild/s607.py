from copy import deepcopy
from math import pi, sqrt, cos, sin, cosh, sinh
from functools import lru_cache
import numpy as np

a=.6
b=sqrt(1-a*a)
m=a/b
g=a/b**2
k=np.ones(3)/sqrt(3.)
omega=sqrt(1+m*m)
v=k/omega
Bstar=(1+4*m*m)/6


def need(x,key):
    if not x:
        raise ValueError(key)


def vertex(d,n):
    t=np.arange(n)*(2*pi/n)
    f=d*sqrt(2)*np.cos(t)
    df=-d*sqrt(2)*np.sin(t)[:,None]*np.r_[-omega,k]
    du=(d*d*g*omega**2/m**2*np.cos(2*t))[:,None]*np.r_[1.,-v]
    def sq(z):
        return z[:,:,None]*z[:,None,:]
    mat=(np.diag([-1.,1.,1.,1.])+sq(df)+sq(du)
         -sq((np.sin(f)/b)[:,None]*(du+np.r_[a,0.,0.,0.])))
    quad=(df[:,0]**2-(df[:,1:]**2).sum(axis=1)-m*m*f*f)/2
    measured=np.mean(1-np.sqrt(-np.linalg.det(mat))-quad)/d**4
    row=dict(d=d,n=n,value=measured,error=abs(measured+(1+2*m*m)/4))
    for label,e in [('axis',k),('oblique',np.eye(3)[0])]:
        q=d*(e+(omega/m-1)*(k@e)*k)
        def om(p):
            return sqrt(m*m+p@p)
        lam=om(k+q/2)-om(k-q/2)
        row[label]=abs(lam**2/(q@q-lam**2)-(k@e)**2/m**2)
    return row


def trial(n,steps,axial=False):
    dim=1 if axial else 3
    P=1. if axial else 4.
    freq=np.fft.fftfreq(n,1/n)
    modes=np.meshgrid(*([freq]*dim),indexing='ij')
    q2=sum(q*q for q in modes)
    along=modes[0] if axial else sum(modes)/sqrt(3)
    B=.5+m*m-(1+m*m)*along**2/np.where(q2>0,q2,1.)
    B[q2==0]=0
    z=np.meshgrid(*([2*pi*np.arange(n)/n]*dim),indexing='ij')
    h=1e-4*np.array([1.,-2.,3.])[:dim]
    initial=1-.2*sum(sin(P*t)*np.cos(x) for t,x in zip(h,z))
    norm=np.mean(initial**2)
    def density(d):
        return np.array([2*np.mean(d*np.cos(x)) for x in z])
    ref=density(initial**2)
    nu=P*sqrt(abs(P*P/4+(-.5 if axial else Bstar)))
    def evolve(end,samples):
        field=initial.astype(np.complex128)
        dt=end/steps
        half=np.exp(-.25j*dt*P**2*q2)
        out=[]
        drift=0.
        for j in range(1,steps+1):
            field=np.fft.ifftn(np.fft.fftn(field)*half)
            pot=np.fft.ifftn(B*np.fft.fftn(abs(field)**2)).real
            field*=np.exp(-1j*dt*pot)
            hat=np.fft.fftn(field)*half
            field=np.fft.ifftn(hat)
            d=abs(field)**2
            drift=max(drift,abs(np.mean(d)-norm))
            if j in samples:
                t=dt*j
                den=density(d)/ref
                cur=np.array([2*np.mean(np.sin(x)*np.imag(field.conj()*np.fft.ifftn(1j*P*q*hat)))
                              for x,q in zip(z,modes)])/ref
                pred=cosh(nu*t) if axial else cos(nu*t)
                flux=-nu/P*sinh(nu*t) if axial else nu/P*sin(nu*t)
                error=max(max(abs(den-pred)),max(abs(cur-flux)))
                out.append(dict(t=t,density=den.tolist(),current=cur.tolist(),
                                target=pred,Jtarget=flux,error=error))
        return out,drift
    if axial:
        out,drift=evolve(.5,[steps])
    else:
        out,drift=evolve(2*pi/nu,[steps//4,steps//2,steps])
        probe,change=evolve(pi/P**2,[steps])
        out+=probe
        drift=max(drift,change)
    return dict(n=n,steps=steps,nu=nu,drift=drift,observations=out,
                error=max(t['error'] for t in out),value=out[-1]['density'][0],target=out[-1]['target'])


@lru_cache(None)
def rule(n):
    return np.polynomial.legendre.leggauss(n)


def width(n,limit):
    R=3.
    x,w=rule(n)
    t=(x+1)*limit/2
    weights=w*limit/2
    z,wt=rule(12)
    symbol=.5+m*m-(1+m*m)*z*z
    # n_hat=pi^(3/2) R^3 exp(-R^2 |p|^2/4) for the unnormalised forward transform.
    U=R**3*pi/4*(wt@symbol)*(weights@(t*t*np.exp(-t*t/2)))
    K=4*pi*R*(weights@(t**4*np.exp(-t*t)))
    err=max(abs(U/(Bstar*(pi/2)**1.5*R**3)-1),abs(K/(1.5*pi**1.5*R)-1))
    return dict(n=n,limit=limit,U=U,K=K,I2=2*K+3*U,error=err)


def compute():
    return dict(vertex=[vertex(d,n) for n in (32,64) for d in (.04,.02,.01)],
                shifts=[trial(n,steps) for n,steps in [(10,64),(14,128),(18,256),(14,256)]],
                axial=[trial(n,steps,True) for n,steps in [(14,128),(18,256)]],
                width=[width(n,r) for n in (48,96) for r in (6,9,12)])


def audit(d):
    vtx,sh,ax,w=[d[z] for z in ('vertex','shifts','axial','width')]
    need([len(x) for x in (vtx,sh,ax,w)]==[6,4,2,6],'counts')
    for key,lim in [('error',.003),('axis',.001),('oblique',.001)]:
        for i in [0,3]:
            need(vtx[i+2][key]<lim and 6*vtx[i+2][key]<vtx[i][key],'vertex '+key)
    need(max(abs(s['value']-t['value']) for s,t in zip(vtx[:3],vtx[3:]))<1e-6,'angular')
    need(sh[2]['error']<.001 and sh[2]['error']*4<sh[0]['error'],'time')
    grid=0.
    for p,q in zip(sh[2]['observations'],sh[3]['observations']):
        for key in ('density','current'):
            grid=max(grid,max(abs(np.array(p[key])-q[key])))
    need(grid<1e-7,'cube')
    for row in sh+ax:
        need(row['drift']<1e-10,'mass')
    for row in sh:
        need(max(row['observations'][-1]['density'])<0,'early return')
    for row in ax:
        need(row['error']<1e-4 and row['value']>1,'axial')
    for row in w:
        need(row['I2']>0 and (row['limit']==6 or row['error']<1e-9),'width')
    return dict(grid=grid,refinement=sh[0]['error']/sh[2]['error'],Bstar=Bstar,
                mass=max(t['drift'] for t in sh+ax))


def mutations(d):
    for group,i,key in [('vertex',5,'error'),('shifts',2,'error'),('axial',0,'drift'),('width',4,'error')]:
        bad=deepcopy(d)
        bad[group][i][key]+=1
        yield bad
    bad=deepcopy(d)
    bad['shifts'][0]['observations'][-1]['density'][1]=1.
    yield bad
