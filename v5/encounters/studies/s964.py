from pathlib import Path
import math as m
import json
import sympy as sp

p=Path(__file__).resolve().parents[1]
r=sp.Rational

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def columns(u,v):
    tx,zx=m.cosh(u),m.sinh(u)
    ty,zy=m.cosh(v),m.sinh(v)
    return ((tx*ty-zx*zy-1)/2)**.5

def measure(shift):
    vals=[1.7*columns(u+shift,v+shift) for u in (.8,1.6) for v in (-.6,.2)]
    a,b,c,d=vals
    factor=(a*a+c*c-b*b-d*d)/(2*(a*c-b*d))
    k=m.sqrt((a*a+c*c-2*factor*a*c)/(factor**2-1))
    return [factor,k]+[1/m.cosh(m.asinh(q/k)) for q in vals]

def jets():
    t,z=sp.symbols('t z')
    h0,b,s,q=r(1,3),r(2,5),r(3,2),r(3,4)
    def row(H,n,g,w,j,l):
        # H, number, X, T, TX, XX. Invert the mean marker to second order.
        x1=(z-b*t)/s
        x=x1-((1-h0)*t*t/2-2*t*x1+x1*x1/2)/s
        htt=l-(1+n*n*q)*H
        y=sp.Poly(H+g*x+w*t+j*t*x+l*x*x/2+htt*t*t/2,t,z)
        return [2*y.nth(1,1),2*y.nth(0,2),n*n*H,-2*y.nth(2,0)+h0*y.nth(0,1)-H]
    a=sp.Matrix([row(*v) for v in [(0,1,0,1,1,0),(0,1,0,0,0,1),
                                    (1,2,0,0,0,0),(2,2,-1,1,2,-3)]])
    def solve(m):
        ans=m[:3,:3].inv()*m[:3,3]
        err=(m[3,:3]*ans)[0]-m[3,3]
        return [*ans,sp.sqrt(ans[0]**2-ans[1]),err]
    good=solve(a)
    a[0,3]+=1
    bad=solve(a)
    profile=[t*z,z**2/2,1+t**2]
    mat=sp.Matrix([[2*sp.diff(f,t,z),sp.diff(f,z,2),n*n*f]
                   for f,n in zip(profile,[1,1,2])])
    return [float(x) for x in good+[bad[-1],mat.det().subs({t:0,z:h0})]]

def cost():
    # Metric of the actual graph with latitude coordinate f=N3.
    a=r(3,5)
    d,l,w=sp.symbols('d l w')
    f=d*2
    dt=sp.Matrix([l,0,0])
    df=sp.Matrix([w,-d*3,d*5])
    G=sp.diag(-1,1,1)+(1-f**2)*dt*dt.T+df*df.T/(1-f**2)
    root=sp.sqrt(-sp.factor(G.det()))
    val=(root-w*root.diff(w)-(l-a)*root.diff(l)).subs({l:a,w:d*4})
    return float(val.diff(d,2).subs(d,0)/2)

def compute_data():
    qs=[1.7*columns(u,-.6) for u in (.8,1.6)]
    other=[2*m.asinh(x/3) for x in qs]
    d={'scale':measure(0),'shift':measure(.57),'jets':jets(),'price':cost(),
       'one_side':[3*columns(x,0)-q for x,q in zip(other,qs)]+
                  [1/m.cosh(other[0]/2)]}
    t,k,n=sp.symbols('t k n')
    y=1+k*t*t/4
    Q=(sp.cosh(2*y)-1)/2
    h,hx,ht,hxx,hxt=sp.symbols('h hx ht hxx hxt')
    htt=hxx-(1+n*n*Q)*h
    E=(ht*ht+hx*hx+(1+n*n*Q)*h*h)/2
    dt=E.diff(t)+E.diff(ht)*htt+E.diff(hx)*hxt+E.diff(h)*ht
    balance=sp.simplify(dt-hxt*hx-ht*hxx)
    d['balance']=[float(balance.subs({t:r(1,2),h:1,n:num,k:sign}))
                  for sign,num in [(1,2),(-1,2),(1,0)]]
    return d

replay_data = compute_data
