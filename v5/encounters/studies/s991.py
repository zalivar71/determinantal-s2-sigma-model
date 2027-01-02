from pathlib import Path
from fractions import Fraction as rat
from math import comb, factorial, pi, sin, cos, exp, sqrt
from cmath import sqrt as root
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def rank(A):
    B=[list(map(rat,row)) for row in A]
    k=0
    for j in range(len(B[0])):
        i=next((i for i in range(k,len(B)) if B[i][j]),None)
        if i is None:
            continue
        B[k],B[i]=B[i],B[k]
        B[k]=[x/B[k][j] for x in B[k]]
        for i in range(k+1,len(B)):
            B[i]=[x-B[i][j]*y for x,y in zip(B[i],B[k])]
        k+=1
    return k

from cmath import phase, exp as cexp

eps=1/64
r=1/16

def target(t):
    x=(t-0.25)/1.5
    if x<=0:
        return 1,0
    if x>=1:
        return 1,0
    a,b=exp(-1/x),exp(-1/(1-x))
    z=cexp(2j*pi*a/(a+b))
    return z,z*2j*pi*a*b*(1/x**2+1/(1-x)**2)/(1.5*(a+b)**2)

def model(t,u):
    v=d=0j
    for j in range(32):
        y,dy=target(t+eps*abs(u)*cos((j+0.5)*pi/32))
        v+=y/32
        d+=dy/32
    return u*u-v,-d

def contour(t,noise):
    values=[]
    error=0
    for i in range(128):
        phi=i*pi/64
        u=1+cexp(1j*phi)/3
        v=model(t,u)[0]
        error=max(error,abs(v-u*u+target(t)[0]))
        values.append(v+noise*cexp(5j*phi))
    return [sum(phase(z/values[i-1]) for i,z in enumerate(values))/(2*pi),
            min(map(abs,values)),error]

def continuation(s):
    last=1
    gap=10
    for j in range(65):
        t=s*j/32
        d=abs(last)
        z=root(d*d-model(t,d)[0])
        last=min((z,-z),key=lambda q:abs(q-last))
        for _ in range(4):
            w=root(abs(last)**2-model(t,abs(last))[0])
            last=min((w,-w),key=lambda q:abs(q-last))
        gap=min(gap,2*abs(last))
    return [last.real,last.imag,gap]

def block(t,x):
    d=t*t-x*x
    v=(1 if t>0 else -1)/(2*pi*sqrt(d))
    return [-t*v/d,v,(2*t*t+x*x)*v/d**2,-t*v/d]

def matrix():
    M=max(sqrt(sum(a*a for a in block(t,4*r))) for t in (2,4))
    times=[-2,0,2]
    chi=[1,0.5,0.25]
    def apply(v,slack):
        w=[]
        for i,t in enumerate(times):
            for l in range(2):
                a=(chi[i]**2+slack*(1-chi[i]**2))*v[2*i+l]
                for j,u in enumerate(times):
                    if i!=j:
                        b=block(t-u,abs(i-j)*r)
                        a+=pi*(2*r)**2*chi[i]*chi[j]*sum(
                            b[2*l+k]*v[2*j+k] for k in range(2))
                w.append(a)
        return w
    h=[1,-1,2,-2,3,-3]
    v=h[:]
    for _ in range(8):
        v=[x+y-z for x,y,z in zip(v,h,apply(v,1))]
    def err(s):
        return max(abs(y-z) for y,z in zip(h,apply(v,s)))
    return [2*pi*(2*r)**2*M,err(1),err(0)]

def cross(a,b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]

def controls():
    rows=[]
    for i in range(3):
        for j in (0,1):
            c=[10*(i+1),20,30]
            c[(i+1)%3]+=j
            v=[-int(i==k) for k in range(3)]
            rows.append(v+cross(c,v)+[0,1,0])
    rows.extend([[0]*6+a for a in ([0,1,0],[-1,0,5],[-1,0,10])])
    def pair(s):
        gx,gy=(0.2,0.3,-0.1),(-0.3,0.15,0.25)
        C=1+sum(x*x for x in gx)
        D=1+sum(y*y for y in gy)
        B=sum(x*y for x,y in zip(gx,gy))
        u,v=s*0.7,s*(-0.9)
        h=sqrt(C*D-B*B+C*u*u+2*B*u*v+D*v*v)
        P=[-u*x-v*y for x,y in zip(gx,gy)]
        return h-1,P+cross([2,4,3],P)+[-v,u,0]
    a,A=pair(1)
    b,B=pair(-1)
    return [rank(rows),a-b,max(abs(x+y) for x,y in zip(A,B))]

def compute_data():
    k=1
    p0=20*k
    s=120*k
    return dict(collars=[max(abs(model(t,u)[i]-(u*u-1 if i==0 else 0))
                              for t in (-2,0,2) for u in (0,1,1j,3+2j,4j)) for i in (0,1)],
                root_minus=continuation(-1),root_plus=continuation(1),
                loop_minus=contour(-1,0)+contour(-1,0.25),
                loop_plus=contour(1,0)+contour(1,0.25),
                block=block(2,4*r)+block(-2,4*r),matrix=matrix(),
                powers=[-1.5*p0-(k-s+2*(s+2*k)/3),-1.5*p0-(-2*p0+8*k)],
                controls=controls())

replay_data = compute_data
