from copy import deepcopy
import numpy as np

cases=((.6,.6),(.8,.4),(.45,.85))


def coefficients(a,k,n,R):
    z=np.arange(-n*R,n*R+1)/n
    x=z/k
    d=1/np.cosh(z)
    b=np.tanh(z)
    integrate=lambda f: np.trapezoid(f,dx=1/(n*k))
    W=integrate(2*a*d*d)
    I=-integrate(2*k*d*2*d*(x*b-1/k))
    phase=2*np.pi*np.arange(8*n)/(8*n)
    g=k*np.sin(phase)/np.sqrt(1-k*k)
    J=0.
    for u in g:
        J+=integrate((2*u*d/(1+(u*d)**2))**2)/len(g)
    def shift(l):
        f=4*np.arctan(np.exp(z+k*l))
        return integrate(b*d*d*(np.cos(f)-1))
    B=(shift(.0001)-shift(-.0001))/.0002
    return dict(a=a,k=k,n=n,R=R,I=I,J=J,W=W,B=B,rate=np.sqrt(J/I))


def frame(k,v,T,X,space):
    w=np.sqrt(1-k*k)
    fac=1/np.sqrt(1-v*v)
    z=k*(X-v*T)*fac
    f=w*(T-v*X)*fac
    d=1/np.cosh(z)
    u=k/w*np.sin(f)*d
    den=1+u*u
    S=2*u/den
    C=(1-u*u)/den
    tt=2*k*d*np.cos(f)/den
    xx=-2*k*u*np.tanh(z)/den
    a,b=(np.zeros_like(v),S) if space else (C,np.zeros_like(v))
    c=fac*(tt-v*xx) if space else fac*(xx-v*tt)
    A=np.zeros((len(v),3,3))
    A[:,1,0]=a
    A[:,2,0]=b
    A[:,2,1]=c
    return A-A.transpose(0,2,1),C


def rk(F,n,h,op):
    h=h/n
    scale=h[:,None,None]
    for j in range(n):
        A=op(j*h)
        B=op((j+.5)*h)
        C=op((j+1)*h)
        v1=F @ A
        v2=(F+scale*v1/2)@B
        v3=(F+scale*v2/2)@B
        v4=(F+scale*v3)@C
        F=F+scale*(v1+2*v2+2*v3+v4)/6
    return F


def crossing(k,n,step):
    v=np.tile([step,-step],4)
    center=np.repeat([0.,1.],4)
    X=.8/k*np.tile([1.,1.,-1.,-1.],2)+center*v
    e=np.tile([0.,-1.,0.],(len(v),1))
    u=np.stack([np.cos(2*v/k),np.zeros_like(v),np.sin(2*v/k)],axis=1)
    F=np.stack([u,e,np.cross(u,e)],axis=2)
    F0=rk(F,n,X,lambda x:frame(k,v,0.,x,True)[0])
    def at(t):
        return rk(F0,n//8,t,lambda s:frame(k,v,s,X,False)[0])
    root=np.zeros_like(v)
    for _ in range(4):
        G=at(root)
        root-=G[:,2,0]/(G[:,2,1]*frame(k,v,root,X,False)[1])
    G=at(root)
    orth=abs(G.transpose(0,2,1)@G-np.eye(3)).max()
    res=abs(G[:,2,0]).max()
    def diff(x):
        return (x[::2]-x[1::2])/(2*step)
    times=diff(root)
    h0=diff(u[:,2])[0]
    h1=diff(F0[:,2,0])[0]
    target=.8+1/np.tanh(.8)
    height_error=max(abs(h0-2/k),abs(h1-2/np.cosh(.8)*(.8*np.tanh(.8)+1)/k))
    return [dict(k=k,n=n,step=step,shift=i,right=times[2*i],left=times[2*i+1],
                 split=k*(times[2*i]-times[2*i+1])/2,
                 mean=(times[2*i]+times[2*i+1])/2,target=target,orth=orth,
                 residual=res,h0=h0,h1=h1,height_error=height_error) for i in range(2)]


def recurrence():
    R,rho,B=1.4,1.2,.9
    rows=[]
    for n in range(-40,0):
        fast=-sum(R**(n-1-l)*R**l for l in range(n,0))
        slow=sum(B**(n-1-l)*R**l for l in range(n-128,n))
        rows.append(dict(n=n,fast=fast,slow=slow,ef=abs(fast-n*R**(n-1))/rho**n,
                         es=abs(slow-R**n/(R-B))/rho**n))
    return rows


def geometry():
    def spectrum(points):
        I=np.eye(3)
        A=np.vstack([np.c_[I,np.cross(I,p).T] for p in points])
        return np.linalg.svd(A,compute_uv=False).tolist()
    return dict(full=spectrum(4*np.eye(3)),line=spectrum([[i,0,0] for i in (4,5,6)]))


def compute():
    return dict(bend=[coefficients(a,k,n,R) for a,k in cases
                      for n,R in ((16,16),(32,16),(64,16),(64,20))],
                clocks=[r for _,k in cases for n in (32,64,128)
                        for step in (.004,.002,.001) for r in crossing(k,n,step)],
                recurrence=recurrence(),geometry=geometry())


def need(ok,key):
    if not ok:
        raise ValueError(key)


def audit(d):
    need(len(d['bend'])==12 and len(d['clocks'])==54,'cases')
    error=grid=0.
    for a,k in cases:
        rows=[r for r in d['bend'] if r['k']==k]
        for name,value in dict(I=4/k,J=4*k,W=4*a/k,B=16/15,rate=k).items():
            for r in rows[1:]:
                error=max(error,abs(r[name]-value)/(1+abs(value)))
                grid=max(grid,abs(r[name]-rows[2][name])/(1+abs(value)))
    need(max(error,grid)<2e-7,'coefficients')
    delta=clock=0.
    for _,k in cases:
        for i in range(2):
            rows=[r for r in d['clocks'] if r['k']==k and r['shift']==i]
            r=rows[-1]
            last=abs(r['split']-r['target'])
            prev=abs(rows[-2]['split']-r['target'])
            need(last<.001 and last<max(1e-7,prev/3),'clock')
            need(abs(r['mean'])<.001 and r['height_error']<.001,'symmetry')
            clock=max(clock,last)
            for s,t in zip(rows[-6:-3],rows[-3:]):
                delta=max(delta,abs(t['split']-s['split']))
                need(max(t['orth'],t['residual'])<2e-7,'frame')
    need(delta<2e-6,'mesh')
    R,rho,B=1.4,1.2,.9
    need(len(d['recurrence'])==40,'history')
    rerr=0.
    for r in d['recurrence']:
        n=r['n']
        rerr=max(rerr,abs(r['fast']-n*R**(n-1))/rho**n,abs(r['slow']-R**n/(R-B))/rho**n)
    need(rerr<1e-10,'recurrence')
    ranks=[sum(x>1e-10 for x in d['geometry'][name]) for name in ('full','line')]
    need(ranks==[6,5],'geometry')
    return dict(error=error,grid=grid,delta=delta,clock=clock,rerr=rerr,rank=ranks[0],line=ranks[1])


def mutations(d):
    for i in range(4):
        t=deepcopy(d)
        if i==0:
            t['bend'][-1]['I']*=-1
        if i==1:
            t['clocks'][-1]['split']=0.
        if i==2:
            t['recurrence'][0]['fast']=0.
        if i==3:
            t['geometry']['line'][-1]=1.
        yield t
