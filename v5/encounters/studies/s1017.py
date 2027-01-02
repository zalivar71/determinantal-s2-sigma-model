from pathlib import Path
import json
from itertools import product
from math import sin,cos,sqrt

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))
def mul(s,x):
    return tuple(s*a for a in x)
def add(x,y,s=1):
    return tuple(a+s*b for a,b in zip(x,y,strict=True))
def norm(x):
    return sqrt(dot(x,x))
def cross(x,y):
    return tuple(x[i]*y[j]-x[j]*y[i] for i,j in ((1,2),(2,0),(0,1)))
def det(m):
    return dot(m[0],cross(m[1],m[2]))
def sinc(x):
    return sin(x)/x if x else 1.

# Rectangles given by corner and oriented sides.
rects=[((0,0,0,0),(.7,0,0,0),(0,.9,0,0)),
       ((1,.1,.2,.3),(0,0,.8,0),(0,0,0,1.1)),
       ((2,-.3,.2,0),(.8,0,0,0),(0,0,1.,0))]
def boundary(rect,w,l,phase):
    x,a,b=rect
    y,z=add(x,a),add(x,b)
    total=0.
    for o,d in ((x,a),(y,b),(add(y,b),mul(-1,a)),(z,mul(-1,b))):
        s=dot(w,d)/2
        total+=dot(l,d)*cos(dot(w,o)+phase+s)*sinc(s)
    return total

def edge(rect,k,h,g,L):
    return -sum(boundary(rect,add(h,k,s),h,g) for s in (-1,1))/L

def area(rect,k,h,g,L):
    x,a,b=rect
    mid=add(x,add(a,b),.5)
    total=0.
    for s in (-1,1):
        w=add(k,h,s)
        total+=sin(dot(w,mid)+s*g)*sinc(dot(w,a)/2)*sinc(dot(w,b)/2)
    return (dot(k,a)*dot(h,b)-dot(k,b)*dot(h,a))*total/L

def waves(equal=False):
    ls=[]
    xs=[]
    gs=[.3,1.2,-.8]
    for v,z in zip(((1,2,3),(-3,1,2 if equal else 5),(2,-4,1)),((1,-1,2),(2,1,-1),(-1,2,2))):
        ls.append((norm(v),*v))
        xs.append((dot(v,z)/norm(v),*z))
    target=[[boundary(r,x,l,g) for x,l,g in zip(xs,ls,gs)] for r in rects]
    out=[]
    for L in (64,4096,262144):
        ks=[mul(L,l) for l in ls]
        hs=[]
        for k,x in zip(ks,xs):
            a=add(x[1:],k[1:],-1)
            hs.append((-norm(a),*a))
        m=[]
        err=split=dev=0.
        for j,r in enumerate(rects):
            row=[]
            o,a,b=r
            half=mul(.5,a)
            r1,r2=(o,half,b),(add(o,half),half,b)
            for i,(h,g) in enumerate(zip(hs,gs)):
                y=sum(edge(r,k,h,g,L) for k in ks)
                exact=sum(area(r,k,h,g,L) for k in ks)
                parts=sum(edge(t,k,h,g,L) for k in ks for t in (r1,r2))
                err=max(err,abs(y-exact))
                split=max(split,abs(y-parts))
                dev=max(dev,abs(y-target[j][i]))
                row.append(y)
            m.append(row)
        out.append([det(target),det(m),dev,err,split,det([m[0],m[1],m[0]])])
    return out

def slice_test():
    x=.37
    raw=[]
    for s in (-5.,.04,3.):
        c=.2*min(1,sqrt(abs(s)))
        A=s/c
        f=1+x*x
        # J: U=A*(1+x^2), V=c*y. R: U=A*y, V_t=-c*f.
        # Oriented rectangle x in [0,x], y in [0,1].
        J=A*c*f-A*c
        R=-(-c*f)*A
        raw.append([abs(J-s*x*x),abs(R-s*f),abs(c*f)])
    return raw

def channels(E,B):
    p1,p2,p3=add(E,B)
    q1=E[0]-B[0]
    return (E[0],B[0],q1+p2,q1+p3)
def gap(y):
    a,b,c,d=y
    q=a-b
    return abs(q)-norm((a+b,c-q,d-q))

def point():
    a=(1.,0.,0.)
    b=(0.,1.,0.)
    zero=mul(0,a)
    def jet(u,v,ut,vt):
        return add(mul(ut,v),mul(-vt,u)),cross(u,v)
    E,B=jet(mul(4,a),zero,0,-.5)
    C,D=jet(mul(4,b),mul(-.5,(0,0,1)),0,0)
    y=mul(.5,add(channels(E,B),channels(C,D)))
    delta=.125
    low=min(gap(add(y,e)) for e in product((-delta,delta),repeat=4))
    u,v=jet((.1,.2,-.8),(.5,.2,.4),.15,-.3)
    err=0.
    for t in (b,(0,0,1)):
        aa,bb=add(a,t),add(t,a,-1)
        z=mul(1/dot(aa,aa),cross(aa,bb))
        err=max(err,abs(dot(aa,u)+dot(cross(z,aa),v)-channels(u,v)[1+int(t.index(1))]))
    a0,b0,c0,d0=channels(u,v)
    q1=a0-b0
    pv=(a0+b0,c0-q1,d0-q1)
    qv=(q1,sqrt(dot(pv,pv)-q1*q1),0)
    ee,bb=mul(.5,add(pv,qv)),mul(.5,add(pv,qv,-1))
    w=mul(1/norm(ee),ee)
    check=jet(mul(2,w),mul(.5,cross(bb,w)),0,-norm(ee)/2)
    err=max(err,norm(add(channels(*check),channels(u,v),-1)))
    return [gap(channels(E,B)),gap(channels(C,D)),gap(y),low,2-(2+sqrt(22))*delta,err,gap(channels(u,v))]

def compute_data():
    return dict(waves=waves(),equal=waves(True),slice=slice_test(),point=point())

replay_data = compute_data
