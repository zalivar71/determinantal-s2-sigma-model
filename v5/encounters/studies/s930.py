from pathlib import Path
import math
import json

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def minor(A,i,j):
    return [r[:j]+r[j+1:] for k,r in enumerate(A) if i!=k]

def det(A):
    if not A:
        return 1
    return sum((-1)**j*v*det(minor(A,0,j)) for j,v in enumerate(A[0]))

u,l,R=.4,1.25,2.

def current(a,c,x,z):
    # Taylor data up to second derivatives at the pole, in the orthonormal frame.
    gzz=-(1+c*c)*l/R
    f,g=c*z,l*x+gzz*z*z/2
    h=(1-f*f-g*g)**.5
    D=[[s,t,-(s*f+t*g)/h] for s,t in [(0,-u*l),(0,l),(0,0),(c,gzz*z)]]
    M=[[dot(di,dj)+((-1 if i==0 else 1) if i==j else 0)
        for j,dj in enumerate(D)] for i,di in enumerate(D)]
    d=(-det(M))**.5
    rows=[[(-1)**(i+j)*det(minor(M,j,i))/d for j in range(4)] for i in range(4)]
    moment=[[dot(row,col) for col in zip(*D)] for row in rows]
    H=d+dot(moment[0],D[0])
    S=[-dot(moment[0],e) for e in D[1:]]
    q,jr,_,jz=[dot(m,[-g,f,0]) for m in moment]
    w=H-a*q-math.sqrt(1-a*a)
    return [H,S[0],w,(S[0]-a*jr)/w,(S[2]-a*jz)/w,q,jr,jz]

def sample(a,c):
    step=1e-20
    dx,dz=([t.imag/step for t in current(a,c,x,z)] for x,z in [(step*1j,0),(0,step*1j)])
    return current(a,c,0,0)[:4]+[dx[3],dz[3],dx[4],dz[4],dz[5],dz[6],dx[7]]

def fraction(v,tangent):
    # Move along the straight ray v + ratio*(v-u) up to the ellipsoid.
    def excess(ratio):
        x=v+ratio*(v-u)
        return x*x+(ratio*tangent)**2+l*l*(x-u)**2-1
    C=excess(0)
    B=(excess(1)-excess(-1))/2
    A=excess(1)-B-C
    root=(-B+math.sqrt(B*B-4*A*C))/(2*A)
    return [root/(1+root),v+root*(v-u),-root*tangent]

def compute_data():
    a=.6
    c=l*math.sqrt(1-u*u)
    tuned=math.sqrt((1-a*a)*(1+c*c)-1)
    data=dict(quiet=sample(0,c), changed=sample(a,c),
              match=sample(a,tuned), reverse=sample(-a,tuned))
    v=data['changed'][3]
    data['radial']=fraction(v,0)
    data['oblique']=fraction(v,.3)
    # First derivatives of a cross y with tangent along coordinate 1.
    def pot(i):
        x,y,z=[int(j==i and j!=1) for j in range(3)]
        return [4*y,-4*x-3*z,3*y]
    x,y,z=map(pot,range(3))
    data['curl']=[y[2]-z[1],z[0]-x[2],x[1]-y[0]]
    def density(t,r):
        return R/r*(1-(r-R-u*t)**2)
    s=1e-20
    t,r=.1,2.2
    data['cylinder']=[(density(t+s*1j,r).imag+u*((r+s*1j)*density(t,r+s*1j)).imag/r)/s]
    # Leading displacement coefficient recovered from rationalized slip.
    a=1e-5
    b=math.sqrt(1-a*a)
    data['transition']=[u/((1+b)*(1+l*l-b)),4*l*l/((1+b)*(1+l*l-b))]
    return data

replay_data = compute_data
