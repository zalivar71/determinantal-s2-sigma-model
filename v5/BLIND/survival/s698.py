from pathlib import Path
import math
import json
import numpy as np

a,v=.6,.6
b,h=math.sqrt(1-a*a),math.sqrt(1-v*v)
base=math.asin(a)
tilt=.45
theta=math.acos(v)
budget=16.
g,w=np.polynomial.legendre.leggauss(72)
g=(1+g)/2
w=w/2


def encode(data):
    return json.dumps(data,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'


def step(x):
    return .5+.5*np.tanh(.5*(1/(1-x)-1/x))


def ramp(z,x):
    angle=base+z*step(np.asarray(x)[...,None]*g)
    return np.stack([(np.cos(angle)-b)@w*x,(np.sin(angle)-a)@w*x],axis=-1)


class Pulse:
    def __init__(self,n,sgn):
        self.target=np.array([-budget/b,sgn*(2*math.pi*n-2*theta)])
        parts=[tilt,-tilt]
        cols=np.array([[math.cos(base+z)-b,math.sin(base+z)-a] for z in parts])
        ramps=np.array([ramp(z,1.) for z in parts])
        self.widths=np.linalg.solve(cols.T,self.target-2*ramps.sum(axis=0))
        if not (np.min(self.widths)>1.): raise ValueError("solver condition")
        self.segments=list(zip(parts,self.widths,cols,ramps))
        self.length=self.widths.sum()+4
        self.start=0.

    def sample(self,u):
        # C,A,L,D from the angle, independent of the requested target at the end.
        q=np.array(u-self.start).reshape(-1)
        ang=np.full(q.size,base)
        sums=np.zeros((q.size,2))
        for z,width,col,term in self.segments:
            mid=(q>=1)&(q<=1+width)
            sums+=np.clip(q-1,0,width)[:,None]*col
            ang[mid]+=z
            for y in (q,2+width-q):
                mask=(y>0)&(y<1)
                ang[mask]+=z*step(y[mask])
                if y is q:
                    sums[y>=1]+=term
                    if mask.any():
                        sums[mask]+=ramp(z,y[mask])
                else:
                    sums[y<=0]+=term
                    if mask.any():
                        sums[mask]+=term-ramp(z,y[mask])
            q=q-(width+2)
        return np.array([np.cos(ang),np.sin(ang),*sums.T]).reshape((4,)+np.shape(u))


def motion(gp,gm):
    cp,ap,cm,am=math.cos(gp),math.sin(gp),math.cos(gm),math.sin(gm)
    den=(1-v)*ap+(1+v)*am
    return [(cp*(1+v)*am-cm*(1-v)*ap)/den,h*(cp+cm)/den,2*ap*am/den]


def plateau(d):
    gp=base+d
    l,r=.01,1.56
    for _ in range(60):
        gm=(l+r)/2
        if motion(gp,gm)[0]<b*v:
            l=gm
        else:
            r=gm
    return motion(gp,gm)


def data(plus,minus,t,sigma):
    cp,ap,lp,dp=plus.sample(t+sigma)
    cm,am,lm,dm=minus.sample(t-sigma)
    z=(cp+cm)/2
    tz=(cp-cm)/2
    t0=a*t+(dp+dm)/2
    x=b*sigma+(lp-lm)/2
    y=(a*(sigma-v*t)+.5*((1-v)*dp-(1+v)*dm))/h
    den=(1-v)*ap+(1+v)*am
    yt=((1-v)*ap-(1+v)*am)/(2*h)
    ys=den/(2*h)
    return x,y,t0,z,tz,(ap+am)/2,(ap-am)/2,yt,ys,cp,cm,ap,am


def level(p,m,t,j=0.):
    sig=v*t+j*h/a
    for _ in range(10):
        x,y,T,z,tz,tt,ts,yt,ys,*_=data(p,m,t,sig)
        if abs(y-j)<2e-12:
            return [x,tz-z*yt/ys]
        sig-=(y-j)/ys
    raise ArithmeticError('root')


def frame(ang,y,tt,ts,yt,ys,z):
    phase=np.exp(1j*ang)
    s=1/np.cosh(np.clip(y,-300,300))
    t=np.tanh(y)
    def vec(u,z3):
        return np.column_stack((u.real,u.imag,z3))
    u=phase*(v+1j*h*t)
    N=vec(u,h*s)
    dy=vec(1j*h*phase*s*s,-h*s*t)
    dt=vec(1j*u,s*0)
    Pi=(tt[:,None]*dt+yt[:,None]*dy)/z[:,None]
    Nx=(ts[:,None]*dt+ys[:,None]*dy)/z[:,None]
    return N,Pi,Nx


def dot(x,y):
    return (x*y).sum(axis=1)


def snapshot(p,m,t,n,dx,stage,shift):
    center=t*v
    intervals=[(center-130,center+130),(p.start-t-2,p.start-t+p.length+2),
               (t-m.start-m.length-2,t-m.start+2)]
    sig=np.unique(np.concatenate([np.arange(round(lo/dx),round(hi/dx)+1)*dx for lo,hi in intervals]))
    x,y,T,z,tz,tt,ts,yt,ys,cp,cm,ap,am=data(p,m,t,sig)
    N,Pi,Nx=frame(T+math.pi*n,y,tt,ts,yt,ys,z)
    p0=-dot(Pi,Nx)
    H=np.sqrt(1+dot(Nx,Nx)+dot(Pi,Pi)+p0**2)
    V=(Pi-p0[:,None]*Nx)/H[:,None]
    d=np.sqrt((1-dot(V,V))*(1+dot(Nx,Nx))+dot(V,Nx)**2)
    Q=np.cross(N,Pi)
    W=H-a*Q[:,2]-b
    j=p0-a*np.cross(N,(p0[:,None]*Pi-Nx)/H[:,None])[:,2]
    c1,c2=(1+p0)/H,(1-p0)/H
    a1,a2=np.linalg.norm(Pi+Nx,axis=1)/H,np.linalg.norm(Pi-Nx,axis=1)/H
    w1,w2=H*(1-b*c1-a*a1)/2,H*(1-b*c2-a*a2)/2
    wc=W-w1-w2
    jc=j+c2*w1-c1*w2
    shape=a*h/np.cosh(np.clip(y,-300,300))**2
    errors=[H-1/z,d-(1+dot(Nx,Nx))*z,c1-cp,c2-cm,a1-ap,a2-am,
            wc-shape*ys/z,jc-shape*(tz*ys/z-yt)]
    pair=None
    if stage!='during':
        use=abs(y)<6
        arg=a*(x[use]-b*v*t-shift)/(b*h)
        one=arg*0+1
        ref=frame(one*(a*t+math.pi*n),arg,one*a,one*0,one*(-a*v/h),one*a/h,one*b)
        pair=max(np.max(abs(N[use]-ref[0])),np.max(abs(Pi[use]-ref[1])))
    def cum(f):
        return np.cumsum(.5*np.diff(sig)*((f*z)[1:]+(f*z)[:-1]))
    def total(f):
        return cum(f)[-1]
    mass=cum(wc)
    i=np.searchsorted(mass,a*h)
    median=x[i]+(x[i+1]-x[i])*(a*h-mass[i-1])/(mass[i]-mass[i-1])
    phase=np.unwrap(np.arctan2(N[:,1],N[:,0]))
    sums=[total(H-1/b),total(p0),total(Q[:,2]-a/b),total(W),total(wc),
          total(Q[:,0]),total(Q[:,1]),(phase[-1]-phase[0])/(2*math.pi)]
    return dict(stage=stage,ds=dx,sums=sums,res=max(np.max(abs(e)) for e in errors),
                pair=pair,median=median-level(p,m,t)[0])


def experiment(n,first):
    p,m=Pulse(n,1),Pulse(n,-1)
    M=max(p.length,m.length)
    p.start=(1+v)*(0 if first==1 else 8*M)
    m.start=(1-v)*(0 if first==-1 else 8*M)
    j=first
    pulse=p if first==1 else m
    r=.38
    c,A,L,D=pulse.sample(r)
    lam=1-j*v
    # y=0 and the first argument is on the rising ramp.
    t=(r+lam*D/(2*a))/(1+j*v)
    z=base+tilt*step(r)
    zp=tilt*.25*(1/r**2+1/(1-r)**2)/math.cosh(.5*(1/(1-r)-1/r))**2
    B=lam*A+(1+j*v)*a
    rate=2*(1+j*v)*a/B
    du=-j*(1+j*v)*a*(A*B+(c+b)*lam*c)/B**2
    acc=rate*du*zp
    x0,speed=level(p,m,t)
    flank=level(p,m,t,j*.5)[1]
    fd=[]
    for dt in (.002,.001):
        x1=level(p,m,t+dt)[0]
        x2=level(p,m,t-dt)[0]
        fd.append([(x1-x2)/(2*dt)-speed,(x1+x2-2*x0)/dt**2-acc])
    times=[-2*M,4*M,14*M]
    path=[[x-b*v*ts,u] for ts in times for x,u in [level(p,m,ts)]]
    shift=-b/a*(2*math.pi*n-2*theta)
    tests=[snapshot(p,m,t1,n,dx,tag,sh) for dx in (.02,.01)
           for tag,t1,sh in [('before',times[0],0),('during',t,0),('after',times[-1],shift)]]
    return dict(n=n,first=first,path=path,shift=shift,times=times,
                widths=[p.widths.tolist(),m.widths.tolist()],during=[t,speed,acc,flank],
                diff=fd,tests=tests)


def compute():
    return dict(plateau=[plateau(d) for d in (-.04,0.,.04)],
                experiments=[experiment(n,j) for n in (-1,1) for j in (1,-1)])
