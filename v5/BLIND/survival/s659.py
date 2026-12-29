from pathlib import Path
from copy import deepcopy
import json
import numpy as np
from scipy.integrate import simpson, cumulative_simpson

pi=np.pi
unit=np.array([1.,0.,0.])
mesh=(128,256,512,1024)
lines=(32,64,128,256)
radii=(.4,.65)
d=64.


def require(ok,key):
    if not ok:
        raise ValueError(key)


def err(x):
    return float(np.max(np.abs(x)))


def norm(x):
    return np.sqrt(np.sum(x*x,axis=-1))


def shape(r):
    v=np.maximum(1-r*r,1e-10)
    z=np.tanh(r/v)
    return pi*z, pi*(1-z*z)*(1+r*r)/v**2


def Q(t,r):
    t,r=np.broadcast_arrays(t,r)
    h=np.hypot(t,r)
    f,_=shape(h)
    v=-np.sin(f)/np.where(h==0,1,h)
    v=np.where(h>=1,0.,v)
    a,b=t*v,r*v
    return np.stack([1-2*b*b,2*a*b,-2*np.cos(f)*b],axis=-1)


def diff(x,i,n):
    def shift(k):
        return np.roll(x,-k,axis=i)
    return n/12*(8*(shift(1)-shift(-1))-(shift(2)-shift(-2)))


def wall(n):
    t=np.arange(-n,n+1)/n
    r=np.arange(n+1)/n
    f,df=shape(r)
    h=1/n
    volume=2/pi*simpson(np.sin(f)**2*df,dx=h)
    ans=[]
    for a in range(0,n+1,48):
        b=min(n+1,a+48)
        y=np.arange(a-2,b+2)/n
        q=Q(t[:,None],y[None,:])
        qr=diff(q,1,n)[:,2:-2]
        q=q[:,2:-2]
        qt=diff(q,0,n)
        er=np.sum(q*np.cross(qt,qr),axis=-1)
        ep=-qt[...,0]
        area=-qr[...,0]
        def read(u,v):
            x=cumulative_simpson(u,dx=h,axis=0,initial=0.)
            y=cumulative_simpson(v,dx=h,axis=0,initial=0.)
            return -simpson(x*v-y*u,dx=h,axis=0)/(8*pi)
        w=1-q[...,0]
        ans.append(np.stack([read(er,ep),read(w*er,w*ep),read(er-area,ep),
                             read(er,-ep),read(er,0*ep),2*pi*area[n],2*pi*abs(area[n])]))
    keys=['history','weight','shift','mirror','single','signed','absolute']
    return dict(n=n,volume=volume,**dict(zip(keys,simpson(np.concatenate(ans,axis=1),dx=h,axis=1))))


def rk(y,n):
    h=.5/n
    def rhs(x):
        u,v=x
        ux=diff(u,0,n)
        lap=(16*(np.roll(u,1,0)+np.roll(u,-1,0))-np.roll(u,2,0)-np.roll(u,-2,0)-30*u)*(n*n/12)
        return np.stack((v,lap+np.sum(ux*ux-v*v,axis=-1,keepdims=True)*u))
    a=rhs(y)
    b=rhs(y+h/2*a)
    c=rhs(y+h/2*b)
    f=rhs(y+h*c)
    return y+h/6*(a+2*(b+c)+f)


def replay(n,r):
    t=np.arange(-4*n,4*n)/n
    mid=4*n
    q=Q(abs(t)-2,r)
    q[:mid,1:]*=-1
    state=np.stack([q,np.zeros_like(q)])
    exact=norm(diff(q,0,n))/d
    speed=np.empty_like(q)
    initial=0.
    for i in range(4*n+1):
        u=state[0]
        vec=diff(u[mid-2:mid+3],0,n)[2]
        initial=max(initial,err(u[mid]-unit))
        speed[(mid+i)%(8*n)]=vec
        speed[mid-i]=vec
        if i<4*n:
            state=rk(rk(state,n),n)
    odd=speed.copy()
    odd[:mid]*=-1
    odd[mid]=0.
    odd[0]=0.
    def cost(v):
        return 1-np.sqrt(1-v*v)
    vel=norm(speed)/d
    B=np.sqrt(1-exact*exact)
    exactW=d*np.sum(cost(exact))/n
    W=d*np.sum(cost(vel))/n
    same=err(cost(norm(odd)/d)-cost(vel))
    data=np.stack([speed,odd],axis=1)
    state=np.stack([np.broadcast_to(unit,data.shape),data])
    trace=move=check=opposite=chars=0.
    for i in range(3*n+1):
        u,v=state
        sample=u[mid]
        trace=max(trace,err(sample[0]-q[mid+i]))
        move=max(move,float(norm(sample[0]-unit)))
        check=max(check,err(norm(u)-1))
        opposite=max(opposite,err(sample[1]-unit))
        ux=diff(u[mid-2:mid+3],0,n)[2]
        for sign in (-1,1):
            chars=max(chars,err(norm(v[mid]+sign*ux)/d-exact[mid+i]))
        if i<3*n:
            state=rk(rk(state,n),n)
    dv=err(vel-exact)
    dw=abs(W/exactW-1)
    return dict(n=n,r=r,initial=initial,trace=trace,move=move,check=check,opposite=opposite,
                chars=chars,dv=dv,W=W,exactW=exactW,dw=dw,same=same,B=min(B),
                error=max(initial,trace,check,chars,dv,dw))


def compute():
    return dict(wall=[wall(n) for n in mesh],rays=[replay(n,r) for r in radii for n in lines])


def audit(a):
    w=a['wall']
    require(len(w)==4 and len(a['rays'])==8,'count')
    x=w[-1]
    require(abs(x['mirror']+1)<2e-5,'orientation')
    require(abs(x['weight']-1)<2e-5,'weight')
    require(abs(x['absolute']-8*pi)<.003,'area')
    keys=['history','weight','shift','volume']
    gap=max(abs(x[k]-w[-2][k]) for k in keys+['mirror','signed'])
    require(max(gap,abs(x['signed']),abs(x['single']),*(abs(x[k]-1) for k in keys))<2e-5,'history')
    ratios=[]
    for r in radii:
        rows=[y for y in a['rays'] if y['r']==r]
        y=rows[-1]
        require(y['move']>.3 and y['trace']<.003,'forward')
        require(max(y['opposite'],y['same'])<1e-8,'opposite')
        ratio=y['error']/max(1e-12,rows[-2]['error'])
        require(y['B']>.8 and y['error']<.003 and ratio<.4,'rays')
        ratios.append(ratio)
    return dict(gap=gap,ratios=ratios)


def mutations(a):
    for group,key,value in [('wall','mirror',1.),('wall','weight',.5),('wall','absolute',4*pi),
                            ('rays','move',0.),('rays','opposite',1.)]:
        b=deepcopy(a)
        b[group][-1][key]=value
        yield b



tests=audit
from pathlib import Path
import json
import numpy as np



def rk(y,n):
    h=.5/n
    def rhs(x):
        u,v=x
        lap=(16*(np.roll(u,1,0)+np.roll(u,-1,0))-np.roll(u,2,0)-np.roll(u,-2,0)-30*u)*(n*n/12)
        return np.stack((np.cross(v,u),np.cross(u,lap)))
    a=rhs(y)
    b=rhs(y+h/2*a)
    c=rhs(y+h/2*b)
    f=rhs(y+h*c)
    return y+h/6*(a+2*(b+c)+f)


def replay(n,r):
    t=np.arange(-4*n,4*n)/n
    mid=4*n
    q=Q(abs(t)-2,r)
    q[:mid,1:]*=-1
    state=np.stack([q,np.zeros_like(q)])
    exact=norm(diff(q,0,n))/d
    speed=np.empty_like(q)
    initial=0.
    for i in range(4*n+1):
        u=state[0]
        vec=diff(u[mid-2:mid+3],0,n)[2]
        initial=max(initial,err(u[mid]-unit))
        speed[(mid+i)%(8*n)]=vec
        speed[mid-i]=vec
        if i<4*n:
            state=rk(rk(state,n),n)
    odd=speed.copy()
    odd[:mid]*=-1
    odd[mid]=0.
    odd[0]=0.
    def cost(v):
        return 1-np.sqrt(1-v*v)
    vel=norm(speed)/d
    B=np.sqrt(1-exact*exact)
    exactW=d*np.sum(cost(exact))/n
    W=d*np.sum(cost(vel))/n
    same=err(cost(norm(odd)/d)-cost(vel))
    data=np.stack([speed,odd],axis=1)
    state=np.stack([np.broadcast_to(unit,data.shape),np.cross(unit,data)])
    trace=move=check=opposite=chars=0.
    for i in range(3*n+1):
        u,L=state
        v=np.cross(L[mid],u[mid])
        sample=u[mid]
        trace=max(trace,err(sample[0]-q[mid+i]))
        move=max(move,float(norm(sample[0]-unit)))
        check=max(check,err(norm(u)-1))
        opposite=max(opposite,err(sample[1]-unit))
        ux=diff(u[mid-2:mid+3],0,n)[2]
        for sign in (-1,1):
            chars=max(chars,err(norm(v+sign*ux)/d-exact[mid+i]))
        if i<3*n:
            state=rk(rk(state,n),n)
    dv=err(vel-exact)
    dw=abs(W/exactW-1)
    density=err(1/np.sqrt(1-vel**2)-1/np.sqrt(1-(norm(odd)/d)**2))
    return dict(n=n,r=r,density=density,longitudinal=err(speed[:,0])/d,initial=initial,trace=trace,move=move,check=check,opposite=opposite,
                chars=chars,dv=dv,W=W,exactW=exactW,dw=dw,same=same,B=min(B),
                error=max(initial,trace,check,chars,dv,dw))


def compute():
    return dict(wall=[wall(n) for n in mesh],rays=[replay(n,r) for r in radii for n in lines])


def audit(a):
    result=tests(a)
    for y in a['rays']:
        if y['n']==lines[-1]:
            require(max(y['longitudinal'],y['density'])<1e-8,'physical')
    return result
