from pathlib import Path
import math as m
import json
import cmath as cm

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def add(x,y):
    return (x[0]+y[0],x[1]+y[1],x[2]+y[2])

def sub(x,y):
    return (x[0]-y[0],x[1]-y[1],x[2]-y[2])

def mul(a,x):
    return (a*x[0],a*x[1],a*x[2])

def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]

def norm(x):
    return m.sqrt(dot(x,x))

def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])

c=(1.,0.,0.)
pi=m.pi


def circle(n,r):
    h=m.sqrt(1-r*r)
    out=[c]
    for j in range(1,n):
        s,t=m.sin(2*pi*j/n),m.cos(2*pi*j/n)
        out.append((1-r*r*(1-t),r*s,h*r*(1-t)))
    return out+[c]

def flip(path):
    return [(x,-y,-v) for x,y,v in path]

def join(a,b):
    return a+b[1:]

def meet(a,b):
    row=b[:]
    top=[b[-1]]
    for x in a[1:]:
        nxt=[x]
        for j in range(1,len(row)):
            u=add(nxt[-1],row[j])
            nxt.append(sub(mul(2*dot(u,row[j-1])/dot(u,u),u),row[j-1]))
        row=nxt
        top.append(row[-1])
    return row,top

def move(x,y,v):
    return sub(v,mul(dot(v,y)/(1+dot(x,y)),add(x,y)))

def develop(path):
    e=(0.,1.,0.)
    V=0j
    for x,y in zip(path,path[1:]):
        s=norm(cross(x,y))
        V+=m.atan2(s,dot(x,y))/s*complex(dot(e,y),dot(cross(x,e),y))
        e=move(x,y,e)
    return V,complex(e[1],e[2])

def charge(path):
    v=(0.,0.,0.)
    for x,y in zip(path,path[1:]):
        v=add(v,cross(x,y))
    return v

def angle(x,y):
    return m.atan2(norm(cross(x,y)),dot(x,y))

def rot(P,t):
    b,d=m.cos(t),m.sin(t)
    return [(x,y*b-z*d,y*d+z*b) for x,y,z in P]

def block(k,n):
    r=circle(n,m.sqrt(1-1/k**2))
    return r[:-1]*k+[c]

def d(k):
    return (k*k-1)**1.5/k**2

G=2*pi*d(2)*5

def paths(n):
    a,b=block(2,n),block(3,n)
    t=m.acos(d(2)/d(3))
    return (join(join(a,flip(a[::-1])),join(rot(b,pi+t),rot(b[::-1],-t))),
            join(join(a,a[::-1]),join(b,b[::-1])))

def moments(path):
    v=der=0j
    e=(0.,1.,0.)
    for x,y in zip(path,path[1:]):
        s=norm(cross(x,y))
        w=m.atan2(s,dot(x,y))/s*complex(dot(e,y),dot(cross(x,e),y))
        der+=1j*w*(1+abs(v+.5*w)**2/2)
        v+=w
        e=move(x,y,e)
    return [norm(charge(path)),abs(v),abs(complex(e[1],e[2])-1),abs(der/G-1j)]

def unit(v):
    return mul(1/norm(v),v)

def tangent(P,j):
    if j==0:
        u=sub(mul(4,sub(P[1],P[0])),sub(P[2],P[0]))
    elif j==len(P)-1:
        return mul(-1,tangent(P[::-1],0))
    else:
        u=sub(P[j+1],P[j-1])
    return unit(sub(u,mul(dot(u,P[j]),P[j])))

def quarter(P):
    j=(len(P)-1)//4
    e=tangent(P,0)
    for k in range(j):
        e=move(P[k],P[k+1],e)
    u=tangent(P,j)
    return m.atan2(dot(cross(P[j],e),u),dot(e,u))

def runs(D,eps,h,count):
    C=circle(h,eps)
    z,frame=develop(D)
    first,curv,old,tails=[],[],D[-1],[]
    prev=z
    for j in range(count):
        D,P=meet(C,D)
        now,_=develop(D)
        curv.append(quarter(P))
        if j==0:
            first=[abs((now-prev)/(pi*eps**2*G)-1j)]
            last=tangent(P,h)
            center=D[-1]
        if j==1:
            first+=[(curv[1]-curv[0])/(pi*eps**3*G),norm(sub(tangent(P,0),last))]
            diff=add(sub(D[-1],center),sub(old,center))
            first+=[-diff[1]/(G*(pi*eps**2)**2)]
        tails=[now.imag/(count*pi*eps**2*G),-2*D[-1][1]/(G*(count*pi*eps**2)**2)]
        prev=now
    return first,tails

def compute_data():
    out={}
    D,F=paths(96)
    E,H=paths(192)
    out['base']=moments(D)+moments(E)
    out['null']=moments(F)+[max(abs(dot(x,y)-dot(z,w)) for x,y,z,w in zip(D,D[1:],F,F[1:]))]
    eps=.004
    for k in range(3):
        out['step'+str(k)]=runs(E,eps/2**k,64,2)[0]
    out['joint']=[x for k in range(3) for x in runs(paths(96*2**k)[0],eps/2**k,32*2**k,2)[0]]
    out['mesh']=runs(D,eps/2,32,2)[0]+runs(E,eps/2,128,2)[0]
    a,_=runs(F,eps,32,2)
    out['zero']=[a[1],a[2],a[3]]
    out['series']=runs(E,eps,32,2)[1]+runs(E,eps/2,32,8)[1]
    return out

replay_data = compute_data
