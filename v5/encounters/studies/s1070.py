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

delta=.03
L=delta/(8*pi)

def pulse(n,psi):
    d=psi/(4*pi)
    u=m.sqrt((4-d*d)/3)
    z,w=(u-d)/2,(u+d)/2
    r,s=m.sqrt(1-z*z),m.sqrt(1-w*w)
    P,Q=circle(n,r),circle(n,s)
    X=join(join(P,flip(P)),join(Q,flip(Q))[::-1])
    # Exact return along the last filler arc can be omitted from the calculation.
    return X

def arc(count,axis=0):
    return [(m.cos(j*L/count),m.cos(axis)*m.sin(j*L/count),m.sin(axis)*m.sin(j*L/count))
            for j in range(count+1)]

def z(P):
    return -charge(P)[1]/((len(P)-1)*m.sin(L/(len(P)-1)))

def force(P,X):
    R,Y=meet(X,P)
    balance=sub(add(charge(P),charge(X)),add(charge(R),charge(Y)))
    return R,-charge(Y)[1]/((len(P)-1)*m.sin(L/(len(P)-1))),norm(balance)

def residual(P,Q):
    return max(norm(sub(x,y)) for x,y in zip(P,Q))

def align(P,n,t,target):
    left,right=t-pi/24,t+pi/24
    y0=z(meet(pulse(n,left),P)[0])-target
    y1=z(meet(pulse(n,right),P)[0])-target
    if y0*y1>=0:
        raise ValueError('bracket')
    for _ in range(31):
        a=(left+right)/2
        R,_=meet(pulse(n,a),P)
        if (z(R)-target)*y0>0:
            left=a
        else:
            right=a
    return R,a

def run(n,nb):
    X=pulse(n,pi/2)
    U=arc(nb)
    R,r,b=force(U,X)
    O,o,f=force(R,X[::-1])
    S,s,g=force(R,pulse(n,pi))
    M,u,h=force(U,pulse(n,-pi/2))
    N,v,i=force(M,pulse(n,pi))
    err=abs(develop(X)[1]-1j)
    data={'turn':[err,norm(charge(X)),max(b,f,g,h,i),abs(r+z(R)),abs(s-z(R)+z(S))],
          'strong':[r,s,u,v,residual(U,O),abs(o+r),1-z(R)]}
    R,r,_=force(U,pulse(n,pi/2-4*delta))
    S,s,_=force(R,pulse(n,4*delta))
    data['weak']=[r,s,(m.cos(2*delta)-m.cos(3*delta)),1-m.cos(5*delta)]
    T=arc(nb,pi/2)
    I,_=meet(X[::-1],T)
    J,j,_=force(I,X)
    K,k,_=force(I,pulse(n,-pi/2))
    A,a,_=force(J,X)
    B,b,_=force(K,X)
    data['edge']=[z(I),residual(J,T),1-z(J),j,k,a,b]
    return data

def compute_data():
    small=run(64,8)
    d=run(128,16)
    d['refine']=[small['turn'][0],d['turn'][0],small['weak'][1],d['weak'][1],
                 small['strong'][-1],d['strong'][-1]]
    n=96
    D=arc(8)
    P,a=align(D,n,pi/6,.5)
    Q,b=align(D,n,5*pi/6,.5)
    X=pulse(n,pi/6)
    d['matched']=[a,b,z(P),z(Q),force(P,X)[1],force(Q,X)[1]]
    X=pulse(n,pi/2)
    R,_=meet(X,D)
    S,s=align(R,n,pi/2,0.)
    T,_=meet(X[::-1],R)
    d['recovery']=[s,z(S),z(T),residual(S,D)/L,residual(T,D)/L,force(S,X)[1],force(T,X)[1]]
    return d

replay_data = compute_data
