from pathlib import Path
import math
import json
import numpy as np

L=2*math.pi
beta=.8


def encode(data):
    return json.dumps(data,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'


def solve(sign,delta,Y,n,target=None):
    dy=Y/n
    dx=10.24/n
    u=np.full(n+1,delta)
    def f(y):
        z=np.sin(y)
        return sign*dy*(np.cumsum(z)-.5*(z[0]+z))
    def advance(q,h):
        a=f(q)
        b=f(q+.5*h*a)
        c=f(q+.5*h*b)
        d=f(q+h*c)
        return q+(a+2*b+2*c+d)*h/6
    m=math.ceil(L/dx)
    for _ in range(m):
        u=advance(u,L/m)
    start=float(u[-1])
    u-=delta
    x=L
    peak=max(abs(start),float(np.max(abs(u))))
    if target is None:
        if start>=beta:
            raise ValueError('early threshold')
        while x<500:
            v=advance(u,dx)
            if v[-1]>=beta:
                lo,hi=0.,dx
                for _ in range(32):
                    mid=(lo+hi)/2
                    if advance(u,mid)[-1]>=beta:
                        hi=mid
                    else:
                        lo=mid
                x+=hi
                u=advance(u,hi)
                break
            u=v
            x+=dx
        else:
            raise ValueError('threshold not seen')
    else:
        m=math.ceil((target-L)/dx)
        for _ in range(m):
            u=advance(u,(target-L)/m)
            peak=max(peak,float(np.max(abs(u))))
        x=target
    return dict(x=x,u=float(u[-1]),before=start,turn=float(u[-1])-start+delta,peak_bound=peak)


def threshold(D,n):
    delta=math.exp(-D)
    neg=solve(1,delta,L,n)
    pos=solve(-1,delta,L,n,neg['x'])
    neg.pop('peak_bound')
    return dict(D=D,n=n,neg=neg,pos=pos,ratio=4*neg['x']*L/D**2)


def grid(sign,delta,n):
    # Discrete sphere net. D is the reflection of A in the line of B+C.
    x=np.arange(2*n+1)*L/n
    y=np.arange(n+1)/n
    F=np.empty((2*n+1,n+1,3))
    F[:,0,0]=np.cos(x)
    F[:,0,1]=np.sin(x)
    F[:,0,2]=0.
    F[:n,0,1]*=math.cos(delta)
    F[:n,0,2]=np.sin(x[:n])*math.sin(delta)
    F[n,0]=[1.,0.,0.]
    F[0,:,:]=np.column_stack([np.cos(y),-sign*np.sin(y),np.zeros_like(y)])
    def reflect(A,B):
        return 2*B*(np.sum(A*B,axis=1)/np.sum(B*B,axis=1))[:,None]-A
    for j in range(2,3*n+1):
        a=np.arange(max(1,j-n),min(j-1,2*n)+1)
        b=j-a
        F[a,b]=reflect(F[a-1,b-1],F[a-1,b]+F[a,b-1])
    length=max(float(np.max(abs(np.linalg.norm(np.diff(F,axis=i),axis=2)-s)))
               for i,s in enumerate([2*math.sin(math.pi/n),2*math.sin(.5/n)]))
    norm=float(np.max(abs(np.linalg.norm(F,axis=2)-1)))
    # Outgoing curve only. Compare the incoming and outgoing geodesic tangents.
    C=F[n:,-1]
    normal=np.cross(C[:-1],C[1:])
    normal/=np.linalg.norm(normal,axis=1)[:,None]
    def angles(a,b,c):
        return np.arctan2(np.sum(np.cross(a,b)*c,axis=-1),np.sum(a*b,axis=-1))
    increments=angles(normal[:-1],normal[1:],C[1:-1])
    turn=float(increments.sum()+.5*(increments[0]+increments[-1]))
    def derivative(arr,h):
        return (3*arr[-1]-4*arr[-2]+arr[-3])/(2*h)
    E=derivative(F[:,-1],L/n)
    G=derivative(F[-1,:],1/n)
    E/=np.linalg.norm(E)
    G/=np.linalg.norm(G)
    est=float(angles(-sign*G,E,C[-1]))
    # Traverse back along Y using the same update with the far edge as new data.
    old=F[:,0].copy()
    F=F[:,::-1]
    for j in range(2,3*n+1):
        a=np.arange(max(1,j-n),min(j-1,2*n)+1)
        b=j-a
        F[a,b]=reflect(F[a-1,b-1],F[a-1,b]+F[a,b-1])
    back=float(np.max(abs(old-F[:,-1])))
    ref=solve(sign,delta,1.,1024,2*L)
    return dict(n=n,sign=sign,delta=delta,u=est,turn=turn,reference=ref,
                norm=norm,length=length,back=back,mechanical=stress(E,G))


def stress(E,G):
    a,b=.3,.4
    p,q=a*a,b*b
    v=((1-q)*a*E+(1-p)*b*G)/(1-p*q)
    g=(-(1+q)*a*E+(1+p)*b*G)/(1-p*q)
    def raw(v,g):
        t=1-v @ v
        x=1+g @ g
        r=v @ g
        root=math.sqrt(t*x+r**2)
        H=x/root
        S=-r/root
        T=1-t/root
        return [H-1,S,T,1-root,1-root+(H-1-T)/2]
    base=raw(v,g)
    gain=1/math.sqrt(1-.55**2)
    other=raw(gain*(v+.55*g),gain*(g+.55*v))
    return dict(raw=base,other=other,cos=float(E @ G))


def compute():
    return dict(thresholds=[threshold(D,n) for n in (512,1024) for D in (16,20,24)],
                grid=[grid(s,d,n) for n in (256,512) for s in (-1,1) for d in (.01,-.01,0.)])
