"""Small algebraic regression tests. These do not replace the universal proofs."""
import itertools
from math import sqrt,hypot,pi

def eq(a,b):
    if abs(a-b)>2e-12*(1+abs(a)+abs(b)): raise ArithmeticError((a,b))

def dot(a,b):return sum(u*v for u,v in zip(a,b))
def cross(a,b):return a[0]*b[1]-a[1]*b[0]
def mul(a,b,c,v):return a*v[0]+b*v[1],b*v[0]+c*v[1]
def check(G,p):
    x,y,z=G
    a=1+sum(g[0]**2 for g in G)
    b=sum(g[0]*g[1] for g in G)
    c=1+sum(g[1]**2 for g in G)
    H=sqrt(a*c-b*b+dot(p,mul(a,b,c,p)))
    u,v=V=tuple(q/H for q in mul(a,b,c,p))
    r,s,t=a-u*u,b-u*v,c-v*v
    d=sqrt(r*t-s*s)
    def L(g):return tuple(q/d for q in mul(t,-s,r,g))
    for k,j in zip(L(V),p):eq(k,j)
    eq(H,d+dot(V,p))
    area2=sum(cross(g,h)**2 for g,h in itertools.combinations(G,2))
    P=[-dot(p,g) for g in G]
    if (H-1)**2-dot(P,P)<area2-1e-10:raise ArithmeticError("flux")
    for g,j in zip(G,P):eq(dot(V,L(g)),-j)
    vz=tuple(i+j for i,j in zip(V,z))
    eq(2*(H-1-cross(x,y)-P[2]),(t+r)/d-2+dot(x,L(x))+dot(y,L(y))-2*cross(x,y)+dot(vz,L(vz)))
    eq(cross(V,p),sum(cross(g,L(g)) for g in G))

jets=[((0,0),)*3,((1,0),(0,1),(0,0)),((2,0),(1,0),(3,0)),((1,2),(-2,3),(1,-1))]
for g in jets:
    for p in itertools.product([-2,-.25,0,.25,2],repeat=2):check(g,p)
for a in [.1,.25,.5,.75,.9]:
    T=2*pi/a
    s=sqrt(1-a*a)
    eq(2*pi*a/s-T*(1/s-1),T*(1-s))
print("PASS: 100 tangent jets, 5 one-turn identities")
