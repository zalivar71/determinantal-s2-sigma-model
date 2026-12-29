from pathlib import Path
import json
import numpy as np
from scipy.integrate import simpson
from scipy.spatial.transform import Rotation

P=Path(__file__).resolve().parents[1]
pi=np.pi
e1=np.array([1.,0.,0.])


def encode(d):
    return json.dumps(d,ensure_ascii=False,allow_nan=False,sort_keys=True,indent=2)+'\n'


def norm(x):
    return np.sqrt((x*x).sum(-1))


def err(x):
    return float(np.max(np.abs(x)))


def wall(N,k):
    grid=pi*np.arange(2*N)/N
    chi=np.linspace(pi,0,N+1)
    c=np.cos(grid[:,None]/2)
    s=np.sin(grid[:,None]/2)
    co=np.cos(k*grid)
    si=np.sin(k*grid)
    def mul(a,x,y,z):
        return np.stack((c*a+s*z,c*x+s*y,c*y-s*x,c*z-s*a),axis=-1)
    def diff(q,j):
        return (8*(np.roll(q,-1,j)-np.roll(q,1,j))+np.roll(q,2,j)-np.roll(q,-2,j))*N/(12*pi)
    val=[]
    for u in chi:
        v=np.sin(u)
        w=np.cos(u)
        q=mul(c,s*v*co,s*v*si,s*w+0*co)
        dq=mul(0,s*w*co,s*w*si,-s*v+0*co)
        mat=np.stack((q,diff(q,0),dq,diff(q,1)),axis=-1)
        val.append(float(np.linalg.det(mat).mean()))
    return dict(n=N,k=k,H=float(-2*simpson(val,x=chi)))


def pulse(K,steps):
    M,J,eta=16,17,1/128
    j=2*pi*np.arange(-(J//2),J//2+1)/J
    u,v=np.meshgrid(np.linspace(0,pi,9),np.arange(16)*pi/8)
    axis=np.column_stack(((np.sin(u)*np.cos(v)).ravel(),(np.sin(u)*np.sin(v)).ravel(),np.cos(u).ravel()))
    axis=np.vstack((axis,np.tile([0.,0.,1.],(9,1))))
    sig=np.ones(len(axis))
    sig[-9:]=np.linspace(1.,0.,9)
    zeta=axis[:,2]-1j*axis[:,1]
    z=zeta[:,None]*np.exp(-1j*j)
    w=(1+2*sum((1-h/M)*np.real(z**h) for h in range(1,M)))/J
    width=2*pi/K
    U=np.tile(np.eye(3),(len(axis),1,1))
    mean=np.zeros_like(axis)
    speed=0.
    def step(alpha,c,dt):
        nonlocal U,mean,speed
        beta=c*sig*alpha
        A=np.column_stack((c*axis[:,0],-np.sin(beta),np.cos(beta)))
        speed=max(speed,err(norm(A[:,1:])-1))
        mean+=A*dt
        U=U @ Rotation.from_rotvec(A*(dt*width)).as_matrix()
    x=(np.arange(steps)+.5)/steps
    ramp=1/(1+np.exp(1/x-1/(1-x)))
    for i,angle in enumerate(j):
        for c in ramp:
            step(angle,c,eta/(2*J*steps))
        step(angle,1.,(1-eta)*w[:,i,None])
        for c in ramp[::-1]:
            step(angle,c,eta/(2*J*steps))
    one=Rotation.from_rotvec(width*axis).as_matrix()
    # Full turns for all axes and positions including the cutoff.
    cur=np.tile(np.eye(3),(len(axis),1,1))
    ref=cur.copy()
    worst=0.
    for _ in range(K):
        cur=cur @ U
        ref=ref @ one
        worst=max(worst,err(norm((cur-ref)[:,:,0])))
    bound=2*pi*(1/M+(1+np.sqrt(2))*eta)+6*pi*pi/K
    return dict(K=K,steps=steps,minimum=float(w.min()),partition=err(w.sum(1)-1),
                moment=err(w @ np.exp(1j*j)-(1-1/M)*zeta),speed=speed,
                mean=err(norm(mean-axis)),worst=worst,end=err(norm(cur[:,:,0]-e1)),
                bound=float(bound),all=float(bound+(1+np.sqrt(2))*width),
                orth=err(np.swapaxes(cur,1,2)@cur-np.eye(3))),cur


def reflect(total,old):
    return total*(2*(total*old).sum(-1)/(total*total).sum(-1))[:,None]-old


def inverse(N,amp):
    h=2*pi/N
    t=h*(np.arange(4*N)+.5)/4
    F=amp*(1-np.cos(t))
    A=np.column_stack((0*F,-np.sin(F),np.cos(F)))
    R=Rotation.from_rotvec(A*h/4).as_matrix()
    Q=np.empty((N+1,3))
    Q[0]=e1
    U=np.eye(3)
    for i in range(N):
        for step in R[4*i:4*i+4]:
            U=U @ step
        Q[i+1]=U[:,0]
    # Even reflection in xi. t runs from -N to N in units of h.
    prev=np.vstack((Q[:0:-1]*np.array([1.,-1.,-1.]),Q))
    nxt=prev[2:]+prev[:-2]
    nxt/=norm(nxt)[:,None]
    angles=[]
    initial=0.
    arc=0.
    for i in range(N):
        mid=N-i
        initial=max(initial,err(prev[mid]-e1))
        p=prev[mid+1]
        angles.append(np.arctan2(p[2],p[1]))
        arc=max(arc,abs(np.arctan2(norm(p[1:]),p[0])/h-1))
        if i<N-1:
            prev,nxt=nxt,reflect(nxt[2:]+nxt[:-2],prev[2:-2])
    f=np.unwrap(angles)
    f=np.r_[f[:0:-1],f]
    direction=np.column_stack((0*f,np.cos(f),np.sin(f)))
    prev=np.tile(e1,(len(f)+2,1))
    now=np.cos(h)*e1+np.sin(h)*direction
    error=unit=0.
    for i in range(1,N+1):
        error=max(error,float(norm(now[N-i]-Q[i])))
        unit=max(unit,err(norm(now)-1))
        if i<N:
            prev,now=now,reflect(now[:-2]+now[2:],prev[2:-2])
    return dict(n=N,amp=amp,error=error,unit=unit,arc=float(arc),start=initial,
                angle=err(f),change=err(norm(Q-e1)),
                control=err(norm(Q-np.column_stack((np.cos(np.arange(N+1)*h),
                                                    np.sin(np.arange(N+1)*h),np.zeros(N+1))))))


def compute():
    pulses=[]
    for k in (256,512):
        a,u=pulse(k,8)
        b,v=pulse(k,16)
        pulses.append(dict(coarse=a,fine=b,diff=err(u-v)))
    return dict(walls=[wall(N,k) for k in [1,-1,2,0] for N in [24,48]],
                pulses=pulses,rays=[inverse(N,.7) for N in [128,256,512,1024]]+[inverse(256,0.)])
