from pathlib import Path
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
times=[0.,4.2,6.,9.7,11.3,13.4,18.,30.,40.]
k=np.array([.4275,-.125,.3475,-.1])
v=abs(k)/np.sqrt(1+k*k)


def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'


def step(x):
    a=np.exp(-1/np.maximum(x,1e-100))
    b=np.exp(-1/np.maximum(1-x,1e-100))
    return a/(a+b)


def H(x):
    return step(abs(x)-1)*step(4-abs(x))


def wave(dx):
    dt=2*dx
    size=round(22/dx)
    u=dx*np.arange(-size,size+1)
    t=np.arange(round(40/dt)+1)*dt
    old=np.tile(H(u),(4,1))
    coef=((dt/dx*v)**2)[:,None]
    def lap(a):
        return coef*(a[:,2:]+a[:,:-2]-2*a[:,1:-1])
    y=old.copy()
    y[:,1:-1]+=.5*lap(old)
    out=[old[:,size].copy(),y[:,size].copy()]
    for _ in range(2,len(t)):
        old[:,1:-1]=2*y[:,1:-1]-old[:,1:-1]+lap(y)
        old,y=y,old
        out.append(y[:,size].copy())
    out=np.array(out)
    ref=H(t[:,None]*v)
    cross=[]
    for i,j in zip(*np.where((out[:-1]>.5)!=(out[1:]>.5))):
        f=(.5-out[i,j])/(out[i+1,j]-out[i,j])
        cross.append([int(j),float(t[i]+f*dt)])
    return dict(dx=dx,error=float(np.max(abs(out-ref))),cross=cross,
                margin=float(np.min(1-.9*out)),sample=out[np.rint(np.array(times)/dt).astype(int)].tolist())


def phase(z):
    jump=np.angle(z[1:]*np.conj(z[:-1]))
    return float(jump.sum()/(2*np.pi)),float(np.max(abs(jump)))


def projected(w):
    # Interpolate radial order changes, then compare heights.
    z=-w.imag
    r=np.sqrt(64+16*w.real-z*z)
    r2=np.sqrt(64-16*w.real-z*z)
    diff=r-r2
    ids=np.where(diff[:-1]*diff[1:]<0)[0]
    f=diff[ids]/(diff[ids]-diff[ids+1])
    height=2*((1-f)*z[ids]+f*z[ids+1])
    return [int(np.sign(h*slope)) for h,slope in zip(height,diff[ids+1]-diff[ids])]


def geometry(n):
    s=2*np.pi*(np.arange(n+1)+.371)/n
    A=np.sin(2*s)*(1+.55*np.cos(2*s)+.16*np.cos(s)+.05*np.sin(s))
    chi=np.array([step(2-12*abs(np.angle(np.exp(1j*(s-j*np.pi/2))))/np.pi) for j in range(4)])
    delta=.12
    data=[]
    for t in times:
        layer=H(t*v)@chi
        for b in (2.,.9):
            for lam in (0.,-.01,.01):
                B=delta**2*(1+lam-b*layer)+1j*A
                turns,jump=phase(B)
                root=np.sqrt(B)
                # Select continuous branch by actual Euclidean distances.
                flip=abs(root[1:]-root[:-1])>abs(root[1:]+root[:-1])
                w=root*np.r_[1,np.cumprod(1-2*flip)]
                count=2 if abs(w[0]-w[-1])<abs(w[0]+w[-1]) else 1
                F=w*w-delta**2*(1-b*layer)-1j*A
                N=F/(1+abs(F)**2/4)
                N3=(1-abs(F)**2/4)/(1+abs(F)**2/4)
                err=float(np.max(abs(2*N/(1+N3)-delta**2*lam)))
                signs=[]
                frame=[]
                if count==2:
                    signs=projected(w)
                    near=np.sqrt(B+delta**2*.001)
                    near=np.where(abs(near-w)<abs(near+w),near,-near)
                    frame=[phase(near-w)[0],phase(-near+w)[0]]
                data.append(dict(n=n,t=t,b=b,lam=lam,turns=turns,jump=jump,count=count,
                                 signs=signs,frame=frame,err=err))
    return data


def compute(first=False):
    return dict(times=times,k=k.tolist(),wave=[wave(dx) for dx in (.02,.01)],
                links=geometry(8192 if first else 16384)+geometry(16384 if first else 32768))
