from pathlib import Path
import math as m
import json
import sympy as sp

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def probe(blocks):
    # Extrinsic parallel transport of E1. Coordinates (n,e1,e2).
    U=(0.,1.,0.,0.)
    N=512
    h=1/N
    def add(a,b,t):
        return tuple(v+t*w for v,w in zip(a,b))
    for a,b in blocks:
        def rhs(t,u):
            s=16*t*t*(1-t)**2
            y=32*t*(1-t)*(1-2*t)
            dy=32*(1-6*t+6*t*t)
            X=a*(1+t)+b*s
            f=-y*X
            df=-dy*X-y*(a+b*y)
            c,z=m.cos(s),m.sin(s)
            d,l=m.cos(f),m.sin(f)
            g=u[0]*(-z*y*d-c*l*df)+u[1]*(c*y*d-z*l*df)+u[2]*d*df
            return -c*d*g,-z*d*g,-l*g,g
        for i in range(N):
            t=i*h
            l=rhs(t,U)
            r=rhs(t+h/2,add(U,l,h/2))
            y=rhs(t+h/2,add(U,r,h/2))
            z=rhs(t+h,add(U,y,h))
            U=tuple(v+h*(a1+2*b1+2*c1+d1)/6 for v,a1,b1,c1,d1 in zip(U,l,r,y,z))
    return U[3],m.atan2(U[2],U[1])
def runs(case,a,b):
    if case=='overlap':return probe([(a,b)])
    if case=='xy':return probe([(a,0),(0,b)])
    return probe([(0,b),(a,0)])
def mixed(case,h):
    return sum(i*j*runs(case,i*h,j*h)[0] for i in (-1,1) for j in (-1,1))/(4*h*h)

def compute_data():
    t=sp.Symbol('t')
    s=16*t*t*(1-t)**2
    y=s.diff(t)
    X,Y=1+t,s
    def primitive(f):
        return sp.Poly(f,t).integrate().as_expr()
    def I(f,u=0,v=1):
        p=primitive(f)
        return p.subs(t,v)-p.subs(t,u)
    M=y*y
    hX,hY=I(M*X),I(M*Y)
    tX,tY=I(M*s*X),I(M*s*Y)
    d={'moments':list(map(float,[hX,tX,hY,tY]))}
    diag=I(y**3*X*Y)
    pair=I(s*M*(X*primitive(M*Y)+Y*primitive(M*X)))
    d['decomposition']=list(map(float,[diag,pair]))
    for key in ('overlap','xy','yx'):
        u=mixed(key,.002)
        v=mixed(key,.001)
        d[key]=[u,v,(4*v-u)/3]
    d['single']=[]
    for a,b in ((.01,0),(0,.01),(.01,.01)):
        u,v=runs('xy',a,b)
        w,z=runs('yx',a,b)
        d['single']+=[u-w,v-z]
    d['bins']=[]
    for l in (sp.Rational(1,4),sp.Rational(1,8),sp.Rational(1,16)):
        mass=I(M,0,l)
        err=2*I(s*M*primitive(M),0,l)/mass
        d['bins']+=list(map(float,[mass,err]))
    p1,q1=.25,.4
    a1=p1*(1+q1)/(1-p1*q1)
    b1=q1*(1+p1)/(1-p1*q1)
    d['current']=[a1+b1,a1*(1-q1)/(1+q1)+b1*(p1-1)/(p1+1)]
    d['stay']=[]
    for size in (1,3,7):
        def retained(lo,hi):
            return sum(lo-size<=k<hi-size for k in range(lo,hi))
        a,b=retained(2,7),retained(8,11)
        d['stay'] += [a,b,a*b]
    return d

replay_data = compute_data
