from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
a,c,T,l=.28,.8,2.1,1.2
xx=(.45,1.35)
yy=(-.25,-.15,.15,.25)

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def b(t):
    return m.sqrt(1-t*t)

def kernel(s,r,k2):
    # derivative vectors of the graph in t,z,theta
    ds=(.5,-b(s)/2,s/2)
    dr=(.5,b(r)/2,r/2)
    g=-2*(-ds[0]*dr[0]+ds[1]*dr[1]+ds[2]*dr[2])
    return 4*ds[2]*dr[2]+k2*g

def arm(x,y,pad):
    return [(x+y,a),(l,c),(T-x,a),(pad,c)]

def ordered(parts):
    return [(v,w,t*u/(2 if i==j else 1))
            for i,(t,v) in enumerate(parts) for j,(u,w) in enumerate(parts) if i<=j]

def coeff(x,y,s,r,k2):
    left,right=arm(x,y,s),arm(x,-y,r)
    one=sum(t*u*kernel(v,w,k2) for t,v in left for u,w in right)
    two=sum(t*u*kernel(v,w,k2)*kernel(v1,w1,k2)
            for v,v1,t in ordered(left) for w,w1,u in ordered(right))
    return -one/4,two/16

def lagrange(nodes,z):
    return [m.prod((z-v)/(u-v) for v in nodes if u!=v) for u in nodes]

def read(x,k2,ds,dr):
    ss=[ds+v for v in (.25,1.25,2.25)]
    rr=[dr+v for v in (.5,1.5,2.5)]
    def avg(s,r,n):
        return sum(coeff(x,y,s,r,k2)[n] for y in yy)/len(yy)
    h00,h10,h01,h11=[avg(s,r,0) for s in ss[:2] for r in rr[:2]]
    mixed=h11-h10-h01+h00
    sc=ss[0]-(h10-h00)/mixed
    rc=rr[0]-(h01-h00)/mixed
    return sum(u*v*avg(s,r,1) for s,u in zip(ss,lagrange(ss,sc))
               for r,v in zip(rr,lagrange(rr,rc)))

def sums(x):
    vals=[0.]*4
    for t,v,angle in [(.3,a,.31),(x-.3,a,0),(l,c,0),(T-x,a,0)]:
        dz=t*b(v)
        vy,vz=v*m.cos(angle),v*m.sin(angle)
        h=1/m.sqrt(1-vy*vy-vz*vz)
        for i,value in enumerate((h-1/b(c),-vz*h,vy*h-c/b(c),h-b(c)-c*vy*h)):
            vals[i]+=dz*value
    return vals

def ramp(n,eps):
    for j in range(n):
        t=(j+.5)/n
        z=m.exp(-1/t)
        yield eps/n,a+(c-a)*z/(z+m.exp(-1/(1-t)))

def smooth(x,n):
    eps=.02
    def path():
        yield x,a
        yield from ramp(n,eps)
        yield l,c
        yield from reversed(list(ramp(n,eps)))
        yield T-x,a
        yield from ramp(n,eps)
    P=[0.,0.,0.]
    C=[0.,0.,0.]
    def add(h,v):
        U=[h,h*b(v),h*v]
        for j,(r,s) in enumerate(((0,1),(0,2),(1,2))):
            C[j]+=(P[r]*U[s]-P[s]*U[r])/2
        for i in range(3):
            P[i]+=U[i]
    for h,v in path():
        add(h,v)
    add(-sum(t*u for t,u in zip(P,(1,b(c),c)))/2,c)
    return sum(v*v for v in C)/32

def compute_data():
    out={'metric':[kernel(u,v,k) for u,v in ((a,a),(a,c),(c,c)) for k in (0,1,2,4)],
         'sums':sum((sums(x) for x in xx),[]),
         'ordered':[],'shift':[],'smooth':[(4*smooth(x,512)-smooth(x,256))/3 for x in xx]}
    for k in (0,1,2,4):
        for x in xx:
            for y in (-.25,.25):
                out['ordered'].extend(coeff(x,y,.4,1.3,k))
        for ds,dr in ((0,0),(.7,.2)):
            out['shift'].append(read(xx[0],k,ds,dr)-read(xx[1],k,ds,dr))
    return out

replay_data = compute_data
