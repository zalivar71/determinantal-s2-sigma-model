import json
from pathlib import Path
from math import comb
import numpy as np
from numpy.polynomial import Polynomial as Poly

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

R=np.array([[1.,.4,.2],[.4,.2,1.],[.2,1.,.4]])
r,s=R[:2]
q=r/s
P=r*s
D=r[:,None]*s+s[:,None]*r
d=np.array([np.sqrt(D[i,i-1]*D[i,i-2]/D[i-1,i-2]) for i in range(3)])
c=np.array([np.sqrt((q[i-1]+q[i-2])/s[i]**3)/abs((q[i]-q[i-1])*(q[i]-q[i-2])) for i in range(3)])
# First three derivatives of x(1+a*x^2) exp(1-1/(1-x^2))
x=Poly([0.,1.])
v=1-x*x
polys=[x+(1+1/(6*P[0]))*x**3]
for k in range(3):
    polys.append(polys[-1].deriv()*v**2+polys[-1]*(4*k*x*v-2*x))

def pair(i,t):
    t=np.asarray(t)
    h=np.maximum(.001,1-t*t)
    b=np.where(abs(t)<1,np.exp(1-1/h),0.)
    H,U,V=[b*polys[k](t)/h**(2*k) for k in (1,2,3)]
    A=np.stack(((H+P[i]*V)/np.sqrt(2),d[i]*U),axis=-1)*c[i]
    B=np.stack(((H-P[i]*V)/np.sqrt(2),0*H),axis=-1)*c[i]
    return np.stack((A,B))

def scans(n):
    t=np.arange(-n,n)/n
    prices=np.stack([np.sum(pair(i,t)**2,axis=(1,2))/n for i in range(3)])
    delta=prices[:,0]-prices[:,1]
    direct=[]
    for a in R:
        row=[]
        for offset in ((0.,0.,0.),(.12,-.29,.34),(0.,12*a[1],24*a[2])):
            u=np.arange(-30*n,30*n)/n
            z=sum(a[i]*pair(i,offset[i]+a[i]*u) for i in range(3))
            val=np.sum(z**2,axis=(1,2))/(2*n)
            row.append(float(abs(val[0]-val[1])))
        direct.append(row)
    return [n,*map(float,abs(R @ delta)),*direct]

def check_rank():
    ratios=[sorted(R[:,(i+1)%3]/R[:,i]) for i in range(3)]
    t=np.array(ratios[0])
    rows=[]
    for h,g in ((1,1),(1,2),(2,1),(2,2)):
        M=(-t[:,None])**np.array([0,h,h+g,2*h+g])
        a=np.array([(-1)**i*np.linalg.det(np.delete(M,i,axis=1)) for i in range(4)])
        rows.append([h,g,float(np.linalg.norm(M @ a)/np.linalg.norm(a)),
                     float(a[0]/a[3]),float(a[1]/a[2])])
    return [float(np.linalg.det(R)),float(np.ptp(ratios,axis=0).max()),rows]

def moment():
    n=4
    u=np.arange(-512,512)/512
    G=pair(0,u)[0]
    H=pair(1,u)[0]
    actual=np.array([((u**k) @ G) @ ((u**(n-k)) @ H)/512**2 for k in range(n+1)])
    matrix=[]; values=[]
    for l in (.5,.75,1.,1.25,1.5):
        row=[comb(n,k)*(-l)**k for k in range(n+1)]
        total=0.
        for j in range(-1280,1281):
            b=j/512
            total+=b**n*np.sum(G*pair(1,b+l*u)[0])/512**2
        matrix.append(row)
        values.append(total)
    est=np.linalg.solve(matrix,values)
    return [float(np.max(abs(actual))),float(np.max(abs(actual-est))),
            float(np.linalg.norm(np.linalg.inv(matrix),np.inf))]

def compute_data():
    G=np.stack([pair(i,0.) for i in range(3)])
    order=((G[0]*G[1]).sum(axis=1)*(G[0]*G[2]).sum(axis=1))**2
    return dict(rank=check_rank(),scans=[scans(128),scans(256)],
                order=order.tolist(),moment=moment())

replay_data = compute_data
