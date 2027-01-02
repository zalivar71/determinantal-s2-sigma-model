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
z=.61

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

def base(n):
    one=circle(n,m.sqrt(1-z*z))
    block=join(one,flip(one))
    return join(block,flip(block[::-1])),join(block,block[::-1])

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

def length(P):
    return sum(angle(x,y) for x,y in zip(P,P[1:]))

def expense(P,w):
    return sum(angle(x,y)**2 for x,y in zip(P,P[1:]))*(len(P)-1)/w

def result(n,eps):
    C=circle(n,eps)
    D,_=base(n)
    row,_=meet(C,D)
    y=row[-1]
    measured=complex(y[1],y[2])/(pi*eps**2*m.sqrt(1-eps**2))
    t=cm.exp(2j*pi*z)
    V=2*(1-t)*m.sqrt(1-z*z)*(t-1)/(1j*z)
    return abs(measured-1j*V),angle(c,y)/(pi*eps**2*abs(V)),V

def compute_data():
    out={}
    eps=.003
    n=96
    C=circle(n,eps)
    D,N=base(n)
    row,top=meet(C,D)
    M=row[-1]
    delta=angle(M,c)
    out['small']=[t for e in (eps,eps/2,eps/4) for t in result(n,e)[:2]]
    v0,u0=develop(D)
    v1,u1=develop(base(2*n)[0])
    er,ratio,V=result(2*n,eps/4)
    out['discrete']=[]
    for k in (n,2*n):
        P=base(k)[0]
        v,U=develop(P)
        for e in (eps,eps/4):
            path=circle(k,e)
            pt=meet(path,P)[0][-1]
            out['discrete'].append(abs(complex(pt[1],pt[2])/(charge(path)[0]/2)-1j*U*v))
    out['refine']=[abs(v0-V),abs(v1-V),abs(u0-1),abs(u1-1),er,ratio]
    zero=meet(C,N)[0][-1]
    out['control']=[delta,angle(zero,c),norm(sub(charge(N),charge(D))),
                    abs(expense(N,48)-expense(D,48))]
    F=C[::-1]
    G=C[:]
    y=meet(join(C,F),join(D,G))[0][-1]
    s=1.
    price=expense(F,s)+expense(G,s)
    out['final']=[angle(y,c),norm(add(charge(F),charge(G))),abs(expense(F,s)-expense(G,s)),
                  price*s/(8*pi*pi*eps*eps),price*s*abs(V)/(8*pi*delta)]
    # From the desired top arc and the actual post-contact side,
    # compute the input, then solve forward again.
    arc=[mul(1/norm(P),P) for P in (add(mul(1-j/n,M),mul(j/n,c)) for j in range(n+1))]
    desired=join(arc,arc[::-1])
    _,bottom=meet(desired,row[::-1])
    _,seen=meet(bottom,row)
    out['temporary']=[angle(seen[n],c),angle(seen[-1],M),norm(charge(bottom)),
                      abs(length(bottom)/(2*delta)-1),expense(bottom,2*s)*s/(2*delta**2)]
    # Equal available laboratory slack in both directions.
    T=2.
    l=2*pi*eps
    width=(T+m.sqrt(T*T-4*l*l))/2
    out['delay']=[width,l*l/width,abs(width+l*l/width-T),2*l*l/width/(2*l*l/T)]
    return out

replay_data = compute_data
