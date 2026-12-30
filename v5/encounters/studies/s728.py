from pathlib import Path
import math
import json
from itertools import product
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,sort_keys=True,allow_nan=False,indent=2,default=float)+'\n'

def geometry():
    rays={}
    for j in range(1,13,2):
        if 13*j-3*(j-1)//2>120:
            break
        dirs=set()
        # Overcount by allowing either sign along either axis at every step.
        for x,y in product(range(-j,j+1),repeat=2):
            t=math.isqrt(x*x+y*y)
            if t*t==x*x+y*y and t%2==1 and abs(x)+abs(y)<=j:
                dirs.add((x/t,y/t))
        rays[str(j)]=sorted(dirs)
    first=min(int(j) for j,d in rays.items() if len(d)>4)
    gap=min(math.hypot(x,y-1) for x,y in rays[str(j-2)] if y!=1.)
    L,D=4096,128
    return dict(rays=rays,first=first,gap=gap,guard=[2*first+1-(j-2),D-11,
         gap*L-D-1-450-50,450-2*D-D-1-56,D-56,56-50])

def dot(k,l):
    return k[1]*l[1]+k[2]*l[2]-k[0]*l[0]

def birth(sign,mask):
    k=[(1,-1,0),(1,1,0),(1,0,sign)]
    terms=[]
    active=[a for a in range(3) if mask & (1<<a)]
    for i,j,h in product(active,repeat=3):
        for signs in product([-1,1],repeat=3):
            v=[tuple(s*t for t in a) for s,a in zip(signs,[k[i],k[j],k[h]])]
            if tuple(map(sum,zip(*v)))!=(1,0,-sign):
                continue
            terms.append(-dot(v[0],v[2])*dot(v[1],v[2])/4)
    return sum(terms,0.)

def bump(x):
    h=np.maximum(1-4*x*x,1.e-24)
    return np.exp(4-4/h)

def cube(x):
    u=bump(x)**3
    return u,-96*x*u/np.maximum(1-4*x*x,1.e-24)**2

def phases(offset):
    aa,bb=np.meshgrid(np.arange(12)*np.pi/6+offset,np.arange(12)*np.pi/6-.37)
    a=[aa,bb]
    k=[(1,0,-1),(1,0,1)]
    # Coefficients of -u_{i,z} Q, with envelope derivatives factored out.
    out=np.zeros((2,5))
    for i,j,h,l in product(range(2),repeat=4):
        value=-dot(k[j],k[l])*dot(k[h],k[l])*np.mean(
            np.sin(a[i])*np.cos(a[j])*np.cos(a[h])*np.sin(a[l]))
        out[i,i+j+h+l]+=value
    return out

def calculate(n):
    x,w=roots_legendre(n)
    x,w=x/2,w/2
    y=np.r_[x-.5,x+.5]
    wy=np.tile(w,2)
    Bx=bump(x[:,None]-x)*bump(x[:,None]+x)
    By=bump(y[:,None]+x)**2*bump(y[:,None]+2*x)
    H=(birth(1,7)/2)*bump(x)[:,None]*((Bx*w) @ By.T)
    moments=[(H**i) @ wy for i in range(5)]
    areas=np.array([(w*moments[4-i]) @ moments[i] for i in range(5)])
    def overlap(d):
        return areas[2]*.25*(w @ (bump(x)**6*bump(x-d)**6))
    cost=.5*(w @ moments[2])*(w @ bump(x)**6)
    rows=[]
    for d in (.12,-.12,0.,1.2):
        def difference(h):
            return (overlap(d+h)-overlap(d-h))/(2*h)
        ds=[difference(h) for h in (.0002,.0001,.00005)]
        fd=[(4*ds[i+1]-ds[i])/3 for i in range(2)]
        U,Up=cube(x-d)
        V,Vp=cube(x)
        pred=areas[2]*.5*(w @ (U**2*V*Vp))
        opposite=areas[2]*.5*(w @ (V**2*U*Up))
        def signal(C):
            a=0.
            b=0.
            for i in range(5):
                if i<4:
                    a+=C[0,i]*areas[i]*.5*(w @ (Up*U**(3-i)*V**i))
                if i>0:
                    b+=C[1,i]*areas[i]*.5*(w @ (Vp*U**(4-i)*V**(i-1)))
            return [a,b]
        kicks=[signal(phases(z)) for z in (0.,.46)]
        rows.append(dict(d=d,I=overlap(d),direct=kicks,pred=pred,other=opposite,fd=fd))
    return dict(n=n,work=cost,j2=areas[2],rows=rows)

def compute():
    samples=[calculate(n) for n in (48,80,120)]
    pairs=[[birth(1,m&7),birth(-1,m>>3)] for m in range(64)]
    return dict(geometry=geometry(),pairs=pairs,samples=samples,phase=phases(0.).tolist())
