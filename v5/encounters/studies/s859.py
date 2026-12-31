from pathlib import Path
import math,json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(a,b):
    return sum(i*j for i,j in zip(a,b))


def wedge(a,b):
    return a[0]*b[1]-a[1]*b[0]


def det(g):
    if not g:
        return 1
    return sum((-1)**i*v*det([row[:i]+row[i+1:] for row in g[1:]])
               for i,v in enumerate(g[0]))


def current(v,x,y,z):
    a=[v,x,y,z]
    g=[[dot(a[i],a[j])+(-1 if i==0 else 1)*(i==j) for j in range(4)] for i in range(4)]
    d=math.sqrt(-det(g))
    k=[(-1)**i*det([row[:i]+row[i+1:] for row in g[1:]])/d for i in range(4)]
    j=wedge(x,y)
    bg=[1+j,-wedge(v,y),wedge(v,x),0]
    h=[l-r for l,r in zip(k,bg)]
    r=[sum(t*w[i] for t,w in zip(h,a)) for i in (0,1)]
    return h+[d-1-j,wedge(v,z)]+r


def tangent(w,dw):
    a=1+abs(w)**2
    b=2*(w.conjugate()*dw).real
    d=2*(a*dw-b*w)/a**2
    return [d.real,d.imag,-2*b/a**2]


def compute_data():
    zero=(0,0)
    x,y=(.4,.3),(-.3,.4)
    v=(.2,-.4)
    jets=[current(v,(1,.3),(.2,.6),(-.4,.7)),
          current(v,x,y,(-v[0],-v[1])),current(zero,x,y,zero),
          current(v,(-v[0],-v[1]),zero,zero)]
    gamma,R,L=1.5,4,13
    u=R/(2*gamma)
    m=int(gamma*L/4)
    filters=[math.erfc(R/(2*math.sqrt(u))),math.exp(-u*gamma**2),
             (math.sin(2)/2)**m,2*m/gamma,4*m/(3*gamma**2*L**2)]
    g,f=(3,1),(-1,4)
    two=[[dot(a,b) for a,b in zip([(-t[1],t[0])]*2,row)]
         for t,row in [(v,[x,y]),[(-v[1],v[0]),[x,y]]]]
    w,dw=.5+1j,(2+1j)*(.1-.3j)
    h=tangent(w,dw)
    return dict(jets=sum(jets,[]),filters=filters,
                pairs=[sum((i+j)**2 for i,j in zip(g,f)),sum((i-j)**2 for i,j in zip(g,f))]+sum(two,[]),
                exact=[dot(h,h),-dot(h,tangent(w,-dw))])

replay_data = compute_data
