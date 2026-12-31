from pathlib import Path
import math as m
import json
import numpy as np
from itertools import permutations
p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

signs=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],float)
faces=((0,2,3),(0,3,1),(0,1,2))
def shape(a=0.,b=0.):
    return signs*np.sqrt([1/3+a,1/3+b,1/3-a-b])
def unit(a):
    return a/np.linalg.norm(a)
def pair(n,angle=0.):
    e=unit(np.cross(n,[1.,0.,0.] if abs(n[0])<.9 else [0.,1.,0.]))
    u=m.cos(angle)*e+m.sin(angle)*np.cross(n,e)
    return np.array([u,np.cross(n,u)]).T

def edge(u,v):
    a=np.cross(u,v)
    s=np.linalg.norm(a)
    k=a/s
    c=float(u @ v)
    cross=np.array([[0,-k[2],k[1]],[k[2],0,-k[0]],[-k[1],k[0],0]])
    R=c*np.eye(3)+(1-c)*np.outer(k,k)+s*cross
    return R,k,m.atan2(s,c)

def walk(n,word):
    P=np.eye(3)
    D=np.zeros(3)
    Q=np.zeros(3)
    start=n[word[0]]
    e=pair(start)[:,0]
    length=0.
    for i,j in zip(word,word[1:]+word[:1]):
        R,k,l=edge(n[i],n[j])
        D+=l*(P.T @ np.cross(k,n[i]))
        Q+=l*k
        P=R @ P
        length+=l
    return [float(e @ P @ e),float(np.cross(start,e) @ P @ e),float(D @ D),float(length),
            *map(float,Q)]

def triangle(c):
    z=m.sqrt(max(0,(1+2*c)/3))
    r=m.sqrt(1-z*z)
    n=np.array([[r*m.cos(t),r*m.sin(t),z] for t in (0,2*m.pi/3,4*m.pi/3)])
    return walk(n,(0,1,2))[:2]

def frames(n):
    bases=[pair(u,j*.43) for j,u in enumerate(n)]
    links={}
    err=0.
    for i,j in permutations(range(4),2):
        u,v=n[i],n[j]
        R,k,l=edge(u,v)
        w=bases[i][:,0]
        err=max(err,float(np.linalg.norm(R @ w-w+(w @ v)*(u+v)/(1+u @ v))))
        a,b=bases[j].T @ R @ w
        links[j,i]=complex(a,b)
    # Choose the star to have transport -1 in numerical coordinates.
    mult=[1]+[-links[i,0] for i in range(1,4)]
    z=[1+.2j,-.5+.7j,.1-.8j,.3+.9j]
    def mismatch(q):
        return sum(abs(mult[j]*q[j]-links[j,i]*mult[i]*q[i])**2
                   for i in range(4) for j in range(i))
    return [err,max(abs(links[j,i]*mult[i]/mult[j]+1) for i,j in links),
            mismatch(z),mismatch([1]*4),mismatch([1,-1,1j,-1j])]

def read(n):
    w=[walk(n,t) for t in faces]
    return np.array([u[1] for u in w]+[w[0][2]-w[1][2],w[1][2]-w[2][2]])
def varied(i,h):
    if i<3:
        return np.array([unit(u+h*np.eye(3)[i]) for u in shape()])
    return shape(h,0) if i==3 else shape(0,h)
def jac(h):
    j=np.array([(read(varied(i,h))-read(varied(i,-h)))/(2*h) for i in range(5)]).T
    return [*map(float,j[:3,:].ravel()),*map(float,j[3:,3:].ravel()),float(np.linalg.det(j))]

def compute_data():
    a=(0,1,2)
    b=(0,1,3)
    n=shape()
    d={'triangles':sum([triangle(c) for c in (-.5,-1/3,0,.4)],[]),'frames':frames(n),
       'diff':jac(1e-5),'fine':jac(5e-6),'face':walk(n,a)[:3]}
    other=shape(.08,-.05)
    d['blind']=sum([walk(other,t)[:2] for t in permutations(range(4),3)],[])
    d['changed']=[walk(other,t)[2] for t in faces]
    for key,w in [('blocks',a+a+b+b),('alternate',a+b+a+b)]:
        data=walk(n,w)
        tests=[walk(n,u[j:]+u[:j]) for u in (w,w[::-1]) for j in range(len(u))]
        d[key]=data+[max(abs(v[2]-data[2]) for v in tests)]
    return d

replay_data = compute_data
