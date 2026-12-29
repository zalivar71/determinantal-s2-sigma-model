from pathlib import Path
import math
import cmath
import json
import numpy as np

period=10*math.pi
ks=(.6,.8)
ws=(.8,.6)
alpha=(.3,-.4)
hs=(.65,.65*.35,.65*.65)


def encode(d):
    return json.dumps(d,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False)+'\n'


def interaction(p,q):
    return ((p-q)/(p+q))**2


def model(k=ks,ang=alpha,write=(),center=True):
    pp=[]
    cc=[]
    for h in write:
        r=h/(1+math.sqrt(1-h*h))
        pp.extend([r,1/r])
        cc.extend([1.,1.])
    if center:
        for i in range(2):
            p=complex(k[i],math.sqrt(1-k[i]**2))
            c=ks[i]/ws[i]*cmath.exp(1j*ang[i])
            for q in pp[::2]:
                c/=interaction(p,q)
            pp.extend([p,p.conjugate()])
            cc.extend([c,c.conjugate()])
    roots=np.array(pp,dtype=complex)
    ex=((roots+1/roots)/2).real
    et=(roots-1/roots)/2
    terms=[]
    for mask in range(1<<len(pp)):
        idx=[j for j in range(len(pp)) if mask>>j&1]
        fac=1j**len(idx)
        for f,j in enumerate(idx):
            for l in idx[:f]:
                fac*=interaction(pp[j],pp[l])
        power=[sum((1j if (j-i)%2==0 else -1j) for j in idx if i<=j<i+2)
               for i in range(len(pp)-4,len(pp),2)] if center else [0,0]
        terms.append((mask,fac,(1.,sum(ex[idx]),sum(et[idx]),*power)))
    return ex,et,cc,terms


def fields(M,t,x,n=5):
    ex,et,cc,terms=M
    # Divide each monomial by the same real exponential, including derivative sums.
    vals=[1.]
    for xx,tt,c in zip(ex,et,cc):
        z=xx*x+tt*t
        cut=np.maximum(z.real,0.)
        vals=[w*np.exp(-cut) for w in vals]+[w*c*np.exp(z-cut) for w in vals]
    sums=[0j]*n
    for mask,f,powr in terms:
        w=f*vals[mask]
        for j in range(n):
            sums[j]+=powr[j]*w
    u=sums[0]
    theta=2*np.angle(u)
    return (theta,*(2*(a/u).imag for a in sums[1:]))


def integrated(M,t,x):
    th,tx,tt,p1,p2=fields(M,t,x)
    return np.sin(2*th)*np.array([tx,tt,p1,p2])


def frame(k,ang,dx):
    # T=0, 3x3 columns n,E,F. The common factor a/b in Pi cancels dx_phys.
    x=np.linspace(-40,40,round(160/dx)+1)
    th,_,tt=fields(model(k,ang),0,x,3)
    A=np.zeros((len(x),3,3))
    A[:,2,0]=np.sin(th)
    A[:,2,1]=tt
    A-=A.transpose(0,2,1).copy()
    f=np.eye(3)
    out=[]
    for i in range(0,len(x),2):
        out.append([f[:,0],np.cos(th[i])*f[:,1]])
        if i+1==len(x):
            break
        r=f @ A[i]
        s=(f+dx*.5*r)@A[i+1]
        w=(f+dx*.5*s)@A[i+1]
        z=(f+dx*w)@A[i+2]
        f=f+dx/6*(r+2*s+2*w+z)
    return np.array(out)


def form(dx):
    step=2e-5
    def var(i,sg):
        data=list(ks+alpha)
        data[i]+=sg*step
        return frame(data[:2],data[2:],dx)
    B=[(var(i,1)-var(i,-1))/(2*step) for i in range(4)]
    def pair(z,t):
        u=(z[:,0]*t[:,1]-z[:,1]*t[:,0]).sum(axis=1)
        return float(dx*(u.sum()-(u[0]+u[-1])/2))
    return dict(dx=dx,rows=[[pair(z,t) for t in B] for z in B[2:]])


def force(M,v,s,dt=.04):
    t=np.linspace(-110,110,round(220/dt)+1)
    a=integrated(M,t+s,v*t).sum(axis=1)*dt
    return -(1-v*v)*a[2:]/2


def cone():
    M=model()
    cols=[]
    for v in (.36,.55):
        for i in range(32):
            r=force(M,v,i*period/32)
            cols.append([*r,r @ ws/v])
    C=np.array(cols).T
    # Scale the desired J to leave a strict slack at every input.
    G=np.vstack((C,np.ones(C.shape[1])))
    def fit(b):
        return np.linalg.lstsq(G,np.array(b),rcond=None)[0]
    q=fit([0,0,0,1])
    d=fit([ws[1],-ws[0],0,0])
    weights=q+.4*q.min()/np.max(abs(d))*d
    return dict(columns=cols,sv=np.linalg.svd(C,compute_uv=False).tolist(),
                weights=weights.tolist(),result=(C @ weights).tolist())


def ray(rho,dt):
    ex,et,cc,terms=model()
    powers=[(f*math.prod(c for j,c in enumerate(cc) if mask>>j&1),*p[1:])
            for mask,f,p in terms]
    v=.55
    m2=1-v*v
    def fun(t,y):
        x,k=y[:2]
        u=ux=up=uq=0j
        for f,c,d,g,h in powers:
            z=f*cmath.exp(c*x+d*t)
            u+=z
            ux+=c*z
            up+=g*z
            uq+=h*z
        th=2*cmath.phase(u)
        energy=math.sqrt(k*k+m2*(1+rho*math.sin(th)**2))
        a=-m2*math.sin(2*th)/energy
        return np.array([k/energy,rho*a*(ux/u).imag,a*(up/u).imag,a*(uq/u).imag])
    y=np.array([-110*v,v,0.,0.])
    for i in range(round(220/dt)):
        t=i*dt-109
        a=fun(t,y)
        b=fun(t+.5*dt,y+.5*dt*a)
        c=fun(t+.5*dt,y+.5*dt*b)
        d=fun(t+dt,y+dt*c)
        y+=dt/6*(a+2*b+2*c+d)
    return dict(rho=rho,dt=dt,R=y[2:].tolist(),shift=(1-math.sqrt(y[1]**2+m2))/rho,
                k=y[1],linear=force(model(),v,1.).tolist())


def record(write):
    v=.36
    delta=[-4*sum(math.atan(w*h/math.sqrt(1-h*h)) for h in write) for w in ws]
    M=model(ang=np.array(alpha)+delta)
    def read(s):
        return float(force(M,v,s)@ws*(-2/(1-v*v)))
    rows=[]
    for cycles in (8,12):
        D=cycles*period
        for dt in (.08,.04):
            t=np.linspace(-D,2*D,round(3*D/dt)+1)
            x=v*(t-D-1)
            def full(center):
                th,_,tt=fields(model(write=write,center=center),t,x,3)
                f=np.sin(2*th)*tt
                return float((f.sum()-.5*(f[0]+f[-1]))*(t[1]-t[0]))
            rows.append(dict(cycles=cycles,dt=dt,full=full(True),empty=full(False)))
    return dict(h=write,phase=delta,inner=[read(s) for s in (.9,1.,1.1)],rows=rows)


def compute():
    return dict(frame=[form(dx) for dx in (.04,.02)],cone=cone(),
                ray=[ray(rho,dt) for rho in (.004,.002) for dt in (.04,.02)],
                record=[record(h) for h in (hs[:1],hs[1:])])
