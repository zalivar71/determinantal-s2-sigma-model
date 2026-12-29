from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre,jv

root=Path(__file__).resolve().parents[1]
a=.6
b=.8
q=.8
names=['pair','left','right','null']


def encode(d):
    return json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+'\n'


def bump(z):
    v=np.maximum(1.-4*z*z,1.e-100)
    return 1.5*np.exp(1-1/v)


def groups(name):
    lobes=[]
    for p,w,k in [(-7.,q,1),(-2.5,3*q,-1),(-.5,q,1)]:
        for i,j in enumerate((-3,-1,1,3)):
            sign=-1 if name=='null' and i in (1,2) else 1
            lobes.append((p+j*w/8,w/4,k*sign))
    mirrored=[(-p,w,-k) for p,w,k in reversed(lobes)]
    if name=='left':
        return lobes
    if name=='right':
        return mirrored
    return lobes+mirrored


def coeff(name):
    # Ordered double integral; same-lobe antisymmetric part vanishes by reflection.
    z,h=roots_legendre(144)
    S=C=B=area=0.
    for p,w,k in groups(name):
        angle=k*bump(z/2)
        s=float(h @ np.sin(angle))*w/2
        c=float(h@(1-np.cos(angle)))*w/2
        B+=float(h@((p+w*z/2)*np.sin(angle)))*w/2
        area+=(S*c-C*s)/2
        S+=s
        C+=c
    return [S,C,B,B+area]


def grid(delta,n):
    chunks=[]
    last=-8.
    for p,w,k in groups('left'):
        lo=p-w/2
        if lo-last>1e-10:
            chunks.append(np.linspace(last,lo,n//2,endpoint=False))
        chunks.append(np.linspace(lo,p+w/2,n,endpoint=False))
        last=p+w/2
    chunks.append(np.linspace(last,0.,n//2,endpoint=False))
    left=np.concatenate(chunks)*delta
    chunks=[]
    last=8*delta
    for v in (.8,1.,1.5,2.):
        chunks.append(np.linspace(last,v,math.ceil((v-last)*n/.6)+1)[1:])
        last=v
    pos=np.r_[-left[::-1],np.concatenate(chunks)]
    return np.r_[-pos[::-1],0.,pos]


def triangle(x,f,center=None):
    # Rows are diagonals of increasing interval length.
    h=np.diff(x)
    df=f[:,:-1]-f[:,1:]
    old=np.zeros_like(f)
    row=df-h*h*np.sin(df)/24
    edge=np.zeros_like(f)
    edge[:,1]=row[:,0]
    col=np.zeros_like(f)
    col[:,-2]=row[:,-1]
    m=None
    for gap in range(2,len(x)):
        v=row[:,1:]+row[:,:-1]
        new=v-old[:,1:-1]-(.25*h[gap-1:]*h[:1-gap])*np.sin(.5*v)
        old,row=row,new
        col[:,-gap-1]=row[:,-1]
        edge[:,gap]=row[:,0]
        if center and gap==center[1]-center[0]:
            m=float(np.sin(row[0,center[0]]))
    return col[:,::-1],edge,m


def solve(r,e,bottom,side):
    # Return correction to bottom + side - corner, two-dimensional quadrature.
    free=bottom[:,:,None]+(side-side[:,0:1])[:,None,:]
    area=-.25*np.diff(r)[None,:,None]*np.diff(e)[None,None,:]
    u=free.copy()
    for _ in range(4):
        mid=.25*(u[:,1:,1:]+u[:,:-1,1:]+u[:,1:,:-1]+u[:,:-1,:-1])
        corr=np.cumsum(np.cumsum(area*np.sin(mid),axis=1),axis=2)
        u[:,1:,1:]=free[:,1:,1:]+corr
    return u


def case(delta,n):
    x=grid(delta,n)
    z=x/delta
    f=np.array([sum(k*bump((z-c)/w) for c,w,k in groups(name)) for name in names])
    start,_,m=triangle(x,f,tuple(np.searchsorted(x,[-.8,.8])))
    i,j=np.searchsorted(x,[1.,1.5])
    if not (x[i]==1 and x[j]==1.5 and x[-1]==2 and np.all(np.diff(x)>0)): raise ValueError("solver condition")
    r=x[:j+1]
    bottom=start[[0,1,2,3,0,0,0,0,0,0,0],:j+1].copy()
    bottom[[6,7,8]]=0.
    # pair,left,right,null with bipolar, pair with +/- single,
    # three respective probes alone, pair with no probe, other old inputs separately below.
    bottom=np.vstack([bottom[:10],start[1:,:j+1]])
    s=np.linspace(0,1,4*n+1)
    first,second=bump(2*s-.5),bump(2*s-1.5)
    pulses=np.array([first-second,first+second,-first-second,0*s])
    rows=[]
    for ratio in (.1,.05):
        eps=ratio*delta**2
        e=eps*s
        _,edge,_=triangle(e,pulses)
        side=edge[[0,0,0,0,1,2,0,1,2,3,3,3,3]]
        sol=solve(r,e,bottom,side)
        end=sol[:,[i,j],-1]
        k=(end[:6]-end[[9,10,11,12,9,9]]-end[[6,6,6,6,7,8]])/eps
        delta_k=(k[:,1]-k[:,0])/delta**2
        low=bottom[0,i:]
        arrival=sol[0,i,:]
        local=solve(r[i:],e,np.array([low,0*low,low]),
                    np.array([arrival,arrival-arrival[0],0*arrival+arrival[0]]))
        inc=(local[:,-1,-1]-local[:,0,-1])-(local[:,-1,0]-local[:,0,0])
        erased=(inc[0]-inc[1]-inc[2])/(eps*delta**2)
        rows.append(dict(delta=delta,n=n,ratio=ratio,y=m,angular=end.tolist(),k=k.tolist(),
                         change=delta_k.tolist(),erase=float(erased),
                         restore=float(np.max(abs(local[0]-sol[0,i:,:])))))
    return rows


def theory():
    z,w=roots_legendre(144)
    sp,cp=[float(.5*w @ v) for v in [np.sin(bump(z/2)),1-np.cos(bump(z/2))]]
    def J(n,r,l):
        t=np.sqrt(r*l)
        return jv(n,t)*math.factorial(n)*(2/t)**n
    def G(r,l):
        return J(0,r,l)/2+(r*r+l*l)*J(2,r,l)/32
    def gl(r,l):
        return -r*J(1,r,l)/8+l*J(2,r,l)/16-r*(r*r+l*l)*J(3,r,l)/384
    c={name:coeff(name) for name in names}
    ig=float(.25*w @ G(1.25+.25*z,2.))
    return dict(moments=c,sp=sp,cp=cp,ig=ig,gm=float(G(.8,.8)),
                gl=[float(gl(v,2.)) for v in (1.,1.5)])


def compute():
    return dict(a=a,q=q,theory=theory(),rows=[row for delta in (.02,.01,.005)
                for n in (24,48) for row in case(delta,n)])
