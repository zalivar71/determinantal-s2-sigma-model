from pathlib import Path
import math as m
import cmath
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

I=[[1,0,0],[0,1,0],[0,0,1]]
O=[[0]*3 for _ in range(3)]
D=[[1,0,0],[0,1,0],[0,0,-1]]
def add(a,b,z=1):
    return [[x+z*y for x,y in zip(r,s)] for r,s in zip(a,b)]
def mul(a,b):
    return [[sum(x*y for x,y in zip(r,s)) for s in zip(*b)] for r in a]
def dist(a,b=O):
    return m.sqrt(sum(abs(x-y)**2 for r,s in zip(a,b) for x,y in zip(r,s)))
def generator(t):
    y,z=t
    return [[0,-z,y],[z,0,0],[-y,0,0]]
def inv(word):
    return [(-x,-y) for x,y in reversed(word)]
def path(word,lam):
    a,d=I,O
    for v in word:
        g=generator(v)
        l=m.hypot(*v)
        b=add(add(I,g,cmath.sin(l*lam)/l),mul(g,g),2*(cmath.sin(l*lam/2)/l)**2)
        d=add(mul(d,b),mul(a,mul(g,b)))
        a=mul(a,b)
    return a,d
def moments(word,n):
    a=[I]+[O]*n
    for v in word:
        g=generator(v)
        b=[I]
        for j in range(1,n+1):
            b.append(add(O,mul(b[-1],g),1/j))
        out=[]
        for j in range(n+1):
            r=O
            for i in range(j+1):
                r=add(r,mul(a[i],b[j-i]))
            out.append(r)
        a=out
    return a

def jet(word):
    # For arc fraction t, dk/dt=-y, dk'/dt=-z*k.
    k,kp=0.,0.
    for y,z in word:
        kp-=z*(k-y/2)
        k-=y
    # scalar projections onto c of n, tangent and normal, Taylor in s.
    # Terms k'' and above cannot enter the first five derivatives of c.n.
    a,b,h=[1.],[0.],[0.]
    for j in range(5):
        a.append(b[j]/(j+1))
        b.append((-a[j]+k*h[j]+(kp*h[j-1] if j else 0))/(j+1))
        h.append((-k*b[j]-(kp*b[j-1] if j else 0))/(j+1))
    return a
def delta(word1,word2):
    return [a-b for a,b in zip(jet(word1),jet(word2))]
def compute_data():
    pi=m.pi
    w=2*pi
    b=pi/4
    t=w*m.sin(b)
    l=w*m.cos(b)
    A=[(t,l)]
    B=[(-t,l)]
    AB=path(A+B,.2)[0]
    BA=path(B+A,.2)[0]
    swapped=[dist(AB,mul(mul(D,BA),D)),dist(AB,BA)]
    U=[(l,-t)]
    V=[(l,t)]
    P=[(w,0.)]
    H=[(0.,w)]
    L=A+inv(A)+P
    R=inv(H)+P+H
    h=lambda word:path(word,.19)[0]
    q=lambda word:path(word,1)[1]
    unknown=[dist(h(L+H),h(H+R)),dist(h(L+H),h(H+L)),dist(q(L),q(R))]
    C=P+H+inv(P)+inv(H)
    F=P+C+inv(P)
    low=moments(C+F,5)
    high=moments(F+C,5)
    zero=[dist(q(C)),dist(q(F))]+[dist(x,y)/w**j for j,(x,y) in enumerate(zip(low,high))]
    n=3
    target=w
    t=target/(4*pi*(-2)**n)
    y=w*t
    z=w*m.sqrt(1-t*t)
    word=[(y,z),(y,-z)]
    T=[(0.,pi)]
    for _ in range(n):
        word=T+word+inv(T)+inv(word)
    rot,der=path(word,1)
    small=path(word,.01j)[0]
    co=moments(word,n+1)
    L=m.fsum(m.hypot(*u) for u in word)
    return dict(mirror=swapped,blind=delta(A+B,B+A),read=delta(U+V,V+U),
                unknown=unknown,zero=zero,
                hiding=[dist(rot,I),dist(der,generator((target,0))),dist(small,I)],
                orders=[dist(co[j])/w**j for j in range(1,n+2)],
                widths=[L/pi,L*L/pi**2])

replay_data = compute_data
