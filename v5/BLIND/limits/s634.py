from copy import deepcopy
from itertools import combinations
import numpy as np

pi=np.pi
u=0.5
a=0.6
rates=(.45,.5,.55)


def branch(o):
    h=np.sqrt(o*o+u*u*(1-o*o)**2)
    v=np.sqrt(1-h*h)
    k=u*(1-o*o)/h
    w=o/h
    K=(k-1j*v*w)/h
    H=(-v*k+1j*w)/h
    c=k/w*v*H/K
    x0=h/k*np.log(k/w/abs(c))
    return v,h,k,w,x0,np.angle(c)-v*w*x0/h


def field(o,t,x):
    v,h,k,w,_,_=branch(o)
    p0=np.sqrt((1-v)/(1+v))*(k+1j*w)
    p=np.array([p0,p0.conjugate(),1/p0,1/p0.conjugate()])
    K=(p+1/p)/2
    H=(p-1/p)/2
    c0=k/w*K[0]/(v*H[0])
    c=[c0,c0.conjugate(),-c0,-c0.conjugate()]
    z=[c[i]*np.exp(K[i]*x+H[i]*t) for i in range(4)]
    tau=1.
    tx=tt=du=dx=dt=0.
    for n in range(1,5):
        for I in combinations(range(4),n):
            term=1j**n
            for i,j in combinations(I,2):
                term*=((p[i]-p[j])/(p[i]+p[j]))**2
            for i in I:
                term=term*z[i]
            L=sum(K[i] for i in I)
            R=sum(H[i] for i in I)
            U=sum(1/K[i] for i in I)
            tau=tau+term
            tx=tx+L*term
            tt=tt+R*term
            du=du+U*term
            dx=dx+L*U*term
            dt=dt+R*U*term
    cs=tau/tau.conjugate()
    xth=2*(tx/tau).imag
    tth=2*(tt/tau).imag
    b=2*du/tau
    rho=((2*dx-b*tx)/tau).real
    j=-((2*dt-b*tt)/tau).real
    energy=.5*(xth*xth+tth*tth+cs.imag**2)
    return cs,xth,tth,b.real,b.imag,rho,j,energy


def row_error(o,n):
    cs,_,tt,_,w,r,j,_=field(o,3,np.arange(96*n+1)/(2*n))
    state=np.zeros((len(cs)//2+1,3))
    state[-1,2]=1.
    def rhs(i,y):
        s=cs[i].imag
        return np.array([s*y[2],tt[i]*y[2],-s*y[0]-tt[i]*y[1]])
    h=-1./n
    for i in range(len(state)-1,0,-1):
        y=state[i]
        k1=rhs(2*i,y)
        k2=rhs(2*i-1,y+h*k1/2)
        k3=rhs(2*i-1,y+h*k2/2)
        k4=rhs(2*i-2,y+h*k3)
        state[i-1]=y+h*(k1+2*k2+2*k3+k4)/6
    return max(abs(state[:,0]-w[::2]).max(),
               abs(1-cs.real[::2]*state[:,2]-r[::2]).max(),
               abs(-cs.imag[::2]*state[:,1]-j[::2]).max())


def start(o,n,R):
    v,h,k,_,_,_=branch(o)
    x=np.arange(R*n+1)/n
    def integ(f):
        return np.trapezoid(f,dx=1/n)
    errors=[]
    for t in (0,3,12):
        cs,_,tt,_,_,rho,_,energy=field(o,t,x)
        errors.extend([abs(integ(rho)-4*u),abs(integ(energy)-4*k/h)])
        if t==0:
            beta=np.r_[np.cumsum(((tt[1:]+tt[:-1])/(-2*n))[::-1])[::-1],0.]
            G=integ(energy)/4
            W=2*a*integ(rho)
            flat=abs(cs.imag).max()
            angle=max(abs(integ(1-np.cos(beta))-4*u),abs(integ(np.sin(beta))))
    time=np.arange(40*n+1)/n
    pressure=field(o,time,0.)[1]**2/(8*G)
    vb=integ(pressure)
    return dict(o=o,n=n,R=R,G=G,W=W,flat=flat,angle=angle,mass=max(errors),
                v=v,vb=vb,cut=abs(vb-integ(pressure[:32*n+1])),frame=row_error(o,n))


def gap(o,t):
    v,h,k,w,x0,phi=branch(o)
    q=o*t+phi
    gamma=v*k/w
    hi=np.zeros_like(q)+np.arcsinh(gamma)/2+.01
    lo=-hi
    for _ in range(51):
        x=(hi+lo)/2
        test=np.sinh(2*x)>gamma*np.sin(2*q-2*v*w*x/k)
        hi=np.where(test,x,hi)
        lo=np.where(test,lo,x)
    return h/k*(hi+lo)/2


def positions(o,t,n,R):
    v,h,k,w,x0,phi=branch(o)
    x=np.arange(n*R+1)/n
    e=field(o,t,x)[-1]
    y=np.trapezoid(x*e,dx=1/n)/np.trapezoid(e,dx=1/n)
    lo,hi=0.,float(R)
    for _ in range(50):
        mid=(lo+hi)/2
        if field(o,t,mid)[3]>6*u:
            hi=mid
        else:
            lo=mid
    m=(lo+hi)/2
    yp=v*t+x0
    return dict(o=o,t=t,n=n,R=R,Y=y,M=m,Yp=yp,Mp=yp+gap(o,t),
                S=abs(field(o,t,y)[0].imag))


def event(o,j):
    return (pi*(j+.5)-branch(o)[-1])/o


def event_gap(o,j):
    t1,t2=event(o,j),event(o,j+1)
    return (gap(o,t2)-gap(o,t1))/(t2-t1)


def clock(j,z):
    o=.5
    v,h,k,w,_,phi=branch(o)
    t=(pi*(j+z)-phi)/o
    target=h/k*(v*k/w)*(1 if z==0 else -1)/(1+(1 if z==0 else -1)*v*v)
    def fixed(r):
        return (gap(r,t)-gap(r,0.))/t
    def smooth(r,n):
        s=np.linspace(0,1,n*j+1)
        return -np.trapezoid((6-12*s)*gap(r,t*s),x=s)/t
    def deriv(fun,d):
        return (fun(o+d)-fun(o-d))/(2*d)
    d=5e-7
    f=deriv(fixed,d)
    arr=[deriv(lambda r:smooth(r,n),d) for n in (64,128,256,512)]
    return dict(j=j,z=z,t=t,target=target,fixed=f,step=abs(f-deriv(fixed,2*d)),
                smooth=arr[-1],history=arr,grid=abs(arr[-1]-arr[-2]),
                stepw=abs(arr[-1]-deriv(lambda r:smooth(r,512),2*d)),
                event=deriv(lambda r:event_gap(r,j),d))


def joint(j,z):
    o=.5
    phase=branch(o)[-1]
    t=(pi*(j+z)-phase)/o
    ep=.4/t
    theory=(gap(o,t+.4/o)-gap(o,t))/.4
    obs=(gap(o+ep,t)-gap(o,t)-gap(o+ep,0.)+gap(o,0.))/.4
    return dict(j=j,z=z,epsilon=ep,target=theory,obs=obs)


def compute():
    grids=[(32,48),(64,48),(128,48),(128,40)]
    j=int(np.ceil((32*.5+branch(.5)[-1])/pi-.5))
    return dict(initial=[start(o,n,r) for o in rates for n,r in grids],
                late=[positions(o,32,n,r) for o in rates for n,r in
                      [(32,72),(64,72),(128,72),(128,64)]],
                events=[positions(.5,event(.5,i),128,72) for i in (j,j+1)],
                probes=[clock(i,z) for i in (4,16,64) for z in (0.,.5)],
                joint=[joint(i,z) for i in (64,256) for z in (0.,.5)])


def require(ok,key):
    if not ok:
        raise ValueError(key)


def audit(d):
    fine=[]
    for o in rates:
        ini=[r for r in d['initial'] if r['o']==o]
        late=[r for r in d['late'] if r['o']==o]
        require(len(ini)==len(late)==4,'cases')
        v,h,k,*_=branch(o)
        for r in ini:
            require(max(r['mass'],abs(r['G']-k/h),abs(r['W']-8*a*u))<2e-7,'G')
            require(max(abs(r['vb']-v),r['cut'])<2e-7,'boundary')
            require(r['flat']<1e-10 and r['angle']<.001,'map')
        for r in ini[2:]:
            require(r['frame']<2e-6,'frame')
        for r in late:
            require(max(abs(r['M']-r['Mp']),abs(r['Y']-r['Yp']))<2e-5,'median')
        for rows,keys,tol in [(ini,'G W mass vb',2e-7),(late,'Y M',2e-5)]:
            for key in keys.split():
                require(max(abs(r[key]-rows[2][key]) for r in rows[1:])<tol,'resolution')
        fine.append(ini[2])
    require(fine[0]['G']>fine[1]['G']>fine[2]['G'] and len({r['v'] for r in fine})==3,'inverse')
    r,s=d['events']
    slopes={k:(s[k]-r[k])/(s['t']-r['t']) for k in ('Y','M')}
    require(max(r['S'],s['S'],*(abs(x-branch(.5)[0]) for x in slopes.values()))<2e-5,'events')
    require(len(d['probes'])==6 and len(d['joint'])==4,'schedule')
    for r in d['probes']:
        require(abs(r['event'])<1e-6,'event derivative')
        if r['j']==64:
            require((1 if r['z']==0 else -1)*r['fixed']>0 and
                    abs(r['fixed']-r['target'])<.05,'clock')
            require(abs(r['smooth'])<.04 and max(r['grid'],r['stepw'],r['step'])<2e-5,'weight')
    for r in d['joint']:
        if r['j']==256:
            require(abs(r['obs']-r['target'])<.02,'joint')
    return dict(event_slopes=slopes,original_slopes={k:.8*y for k,y in slopes.items()},
                max_frame=max(r['frame'] for r in fine),W=8*a*u)


def mutations(d):
    for name,key in [('initial','G'),('initial','vb'),('late','M'),('probes','fixed')]:
        bad=deepcopy(d)
        bad[name][-1][key]=1. if key=='fixed' else 0.
        yield bad
