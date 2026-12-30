from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre,expit

root=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

L=200.
eta=np.diag([-1.,1.,1.,1.])
def dot(x,y): return (x*y).sum(axis=-1)
def disk(x,y,i):
    x,y=np.broadcast_arrays(x,y)
    r=np.hypot(x,y)
    w=np.clip(r,1e-14,1-1.e-14)
    f=np.pi*expit(1/w-1/(1-w))
    h=np.sin(f)/np.where(r>0,r,1)
    first,second,third=np.cos(f),-y*h,-x*h
    u=np.clip(abs(third),1e-14,1)
    sign=(np.sign(third),-np.ones_like(u),-np.sign(third))[i]
    power=1-1/u
    scale=np.sqrt(-np.expm1(2*power)/np.where(u==1,1,1-u*u))
    scale=np.where(u==1,1.,scale)
    return np.stack((scale*first,scale*second,sign*np.exp(power)),axis=-1)

def triangle(a,b,c):
    return 2*np.arctan2(dot(a,np.cross(b,c)),1+dot(a,b)+dot(b,c)+dot(c,a))

def tensor(G):
    g=eta+np.einsum('...ik,...jk->...ij',G,G)
    d=np.sqrt(-np.linalg.det(g))
    return eta-d[...,None,None]*np.linalg.inv(g)

def intersection(k,i):
    if i==1: return [0,0]
    # Scale the geometry by R. Solve for crossings with the two planar discs.
    R=10000.
    tag=1 if i==0 else -1
    radius=20-tag*L/(2*R)
    t=.317+np.arange(k+1)*(-tag*2*np.pi/k)
    x,y=radius*np.cos(t),radius*np.sin(t)
    answer=[]
    for side in (-1,1):
        a,b=side*x,side*y
        hit=np.flatnonzero(b[:-1]*b[1:]<0)
        at=a[hit]-b[hit]*np.diff(a)[hit]/np.diff(b)[hit]
        ok=(at>20-8*L/R+.5*L/R)&(at<26-.5*L/R)
        answer.append(int((-np.sign(np.diff(b)[hit][ok])).sum()))
    return answer

def sample(k,n):
    x,y=np.meshgrid(np.linspace(-1,1,k+1),np.linspace(-1,1,k+1),indexing='ij')
    refs={}
    ans=[]
    for i in range(3):
        N=disk(x,y,i)
        a,b,c,d=N[:-1,:-1],N[1:,:-1],N[1:,1:],N[:-1,1:]
        area=triangle(a,b,c)+triangle(a,c,d)
        dx,dy=np.gradient(N,2/k,2/k,axis=(0,1))
        # Count signed north crossings represented on grid nodes, incl. orientation.
        where=N[:,:,2]>.9999999999
        count=np.sign(np.cross(dx[where],dy[where])[:,2]).sum()
        # At time 8L the readout stops at X=0. Cap the equatorial edge via the south.
        col=N[k//2]
        south=np.array([0.,0.,-1.])
        partial=(area[:k//2].sum()+triangle(col[1:],col[:-1],south).sum())/(4*np.pi)
        cost=[]
        errors=[]
        for R in (10000,20000):
            G=np.stack((dx/L,dx/L,dy/R,np.zeros_like(dx)),axis=-2)
            T=tensor(G)
            if i==0: refs[R]=T
            errors.append(abs(T-refs[R]).max())
            cost.append(T[...,0,0].sum()*(2/k)**2*R*L)
        ans.append(dict(degree=area.sum()/(4*np.pi),partial=partial,count=count,
                        unit=abs(dot(N,N)-1).max(),link=intersection(k,i),
                        work=cost,stress_error=max(errors)))
    h=2/k
    # Incoming speed from the sphere map, no angular formula.
    def velocity(i): return (disk(-.5+h,0,i)-disk(-.5-h,0,i))/(2*h*L)
    va=np.linalg.norm(velocity(0))
    def angle_der(x):
        r=-x
        v=expit(1/r-1/(1-r))
        f=np.pi*v
        z=np.maximum(np.sin(f),1e-14)
        fr=np.pi*v*(1-v)*(1/r**2+1/(1-r)**2)
        power=1-1/z
        return fr*np.exp(power)*abs(np.cos(f))/(z*z*np.sqrt(-np.expm1(2*power)))
    nodes,weights=roots_legendre(n)
    lag=.25*(weights @ (angle_der(-.75+nodes*.25)**2))/L
    def read(v,u):
        # Reconstruct the physical derivatives via the inverse characteristic matrix.
        J=np.array([[1.,u*u],[v*v,1.]])
        dt,dx=np.array([v,u]) @ np.linalg.solve(J, np.array([[1.,-1.],[1.,1.]]))
        G=np.zeros((4,3))
        G[0,0],G[1,0]=dt,dx
        t=tensor(G)
        return [t[0,0],t[0,1],t[2,2]]
    for i in range(3):
        vi=-np.sign(disk(-.5,0,i)[2])*velocity(i)[0]
        ans[i].update(contact=read(va,vi),single=read(0,vi),speed=vi)
    # Change the orientation of only the second inner tube for all three inputs.
    alt=disk(x,-y,0)
    dax,day=np.gradient(alt,2/k,2/k,axis=(0,1))
    altG=np.stack((dax/L,dax/L,day/20000.,np.zeros_like(dax)),axis=-2)
    inner=int(np.sign(np.cross(dax[k//4,k//2],day[k//4,k//2])[2]))
    for row in ans:
        row['balanced']=[row['link'][0],inner*row['link'][1]]
    return dict(inner=inner,flip_error=abs(tensor(altG)-refs[20000]).max(),k=k,n=n,lag=lag,margin=L/2-lag,cases=ans)

def price():
    # Smooth admissible first jets at a point in the tangent plane.
    values=[]
    for a in (0.,.1,1.,7.):
        for c in (.01,.4,3.):
            for v in (.2,.9,.99):
                for b in np.linspace(0,np.pi/2,9):
                    V=v*np.array([math.sqrt(1+a*a)*math.cos(b),math.sqrt(1+c*c)*math.sin(b)])
                    G=np.array([V,[a,0],[0,c],[0,0]])
                    area=np.hypot(c*V[0],a*V[1])
                    values.append(area/tensor(G)[0,0])
    return dict(count=len(values),max_ratio=max(values))

def compute():
    return dict(samples=[sample(k,n) for k,n in [(64,32),(128,64),(256,96)]],price=price())
