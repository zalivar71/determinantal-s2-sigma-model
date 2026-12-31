from pathlib import Path
from math import sqrt,fsum
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(a,b):
    return fsum(x*y for x,y in zip(a,b))


def local(x,y,z,v,w):
    # C = [x y; y z], Y = (v,w)
    det=x*z-y*y
    a,b=(z*v-y*w)/det,(x*w-y*v)/det
    R=sqrt(det*(1-a*v-b*w))
    h=det/R
    q,r=h*a,h*b
    def energy(u):
        s,t=q+u,r-2*u
        return sqrt(det+x*s*s+2*y*s*t+z*t*t)
    xx,xy,yy=x-v*v,y-v*w,z-w*w
    k=h/(xx*yy-xy*xy)
    return [q,r,h,R,k*yy,-k*xy,k*xx,(xx-4*xy+4*yy)/h]+[
        (energy(u)+energy(-u)-2*energy(0))/(u*u) for u in (.001,.0005)]


def rows():
    # N=e3, n=e1, G has two unit rows orthogonal in space, Y=0, M_tensor=I
    points=[(0,0,0),(1,0,1),(0,2,1),(-1,1,1),(1,2,-1)]
    for k,(x,y,z) in enumerate(points):
        block=[[-1,0,0,0,-z,y],[0,-1,0,z,0,-x],[0,0,-1,-y,x,0]]
        for j in range(2):
            yield block[(k+j)%3]+[-j]


def projection():
    ortho=[]
    def perp(x):
        for v in ortho:
            c=dot(x,v)
            x=[a-c*b for a,b in zip(x,v)]
        return x
    B=list(rows())
    pivots=[]
    for col in zip(*B):
        r=perp(col)
        n=sqrt(dot(r,r))
        pivots.append(n)
        ortho.append([a/n for a in r])
    A=[(i*i+2*i)%7-3 for i in range(len(B))]
    shift=[dot(row,[1,-1,2,-2,1,3,-4]) for row in B]
    data=[]
    for x in (A,[a+b for a,b in zip(A,shift)],shift):
        y=perp(x)
        data+=[dot(y,y),max(abs(dot(y,v)) for v in zip(*B))]
    return [min(pivots)]+data


def edge():
    beta=.75
    gamma=1/sqrt(1-beta**2)
    s,z=.2,.9
    u,w=gamma*(s-beta*z),gamma*(z-beta*s)
    kappa,ell=.1,.25
    a=1-beta**2
    beta2,omega=1.5,-.4
    k=beta2**2-1
    return [w*w-u*u,a*w*w,min(ell-kappa,a-ell,1-ell),
            (a+ell)*(a*w)**2-(kappa+ell)*(kappa*u)**2,
            k*(z+beta2*omega*s/k)**2-omega**2*s*s/k,
            1-1**2]


def compute_data():
    return dict(local=local(2,.25,3,.4,-.3)+local(3,-1,4,-.1,.5),
                project=projection(),edge=edge(),period=local(5,0,1,-2,0))

replay_data = compute_data
