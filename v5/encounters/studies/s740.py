from pathlib import Path
import math as m
import json
import numpy as np
import mpmath as mp
import sympy as sp

p=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

q,x,y,z,v=sp.symbols('q x y z v')
G=1+q**2
L=(95*q-81*q**3+45*q**5-11*q**7)/48
saddle=L+(q**2-1)**3/24

def target(poly,n,scale):
    # coefficients in (q+4), then moments of v.
    co=sp.Poly(poly.subs(q,q-4),q)
    return [(-1)**i*co.nth(n-i)/(m.comb(n,i)*scale) for i in range(n+1)]

def gram(N):
    mp.mp.dps=70
    M=mp.mpf
    def vec(arr): return mp.matrix([M(int(a.p))/int(a.q) if hasattr(a,'p') else M(a) for a in arr])
    def grid(n):
        for j in range(-2*n,2*n+1):
            t=M(j)/n
            w=mp.tanh(mp.pi*mp.sinh(t)/2)
            d=1-w*w
            b=mp.exp(1-1/d)
            # log derivatives of the bump
            yield w,b,mp.pi*mp.cosh(t)*d/(2*n)*b,-2*w/d**2,-2/d**2-8*w*w/d**3
    nodes=list(grid(N))
    mon=vec(target(G,5,1))
    mom=[mp.fsum(w*u**j for u,_,w,_,_ in nodes) for j in range(11)]
    C=mp.lu_solve(mp.matrix([[mom[i+j] for i in range(6)] for j in range(6)]),mon)
    def basis(u,b,w,j,k):
        a=[u**i for i in range(8)]
        t=mp.fdot(C,a[:6])
        d=sum(i*C[i]*a[i-1] for i in range(1,6))
        h=sum(i*(i-1)*C[i]*a[i-2] for i in range(2,6))
        g=b*t
        gp=b*(d+j*t)
        gpp=b*(h+2*j*d+(j*j+k)*t)
        return a[:6]+[gpp*a[i]+2*i*gp*a[i-1]+i*(i-1)*g*a[i-2] for i in range(8)],w,t
    def matrix(nod):
        B=mp.matrix(14)
        for node in nod:
            a,w,_=basis(*node)
            for i,t in enumerate(a):
                s=w*t
                for l in range(i+1):
                    B[i,l]+=s*a[l]
        for i in range(14):
            for l in range(i):
                B[l,i]=B[i,l]
        return B
    B=matrix(nodes)
    bcheck=matrix(grid(2*N))
    gcheck=mp.matrix(6,1)
    for node in grid(2*N):
        a,w,t=basis(*node)
        for i in range(6): gcheck[i]+=w*t*a[i]
    def coef(jet,n,scale):
        return [sum(jet[i]*scale*(-1)**i*m.comb(n,i)*m.comb(n-i,j)*4**(n-i-j)
                    for i in range(n-j+1)) for j in range(n+1)]
    def test(poly):
        h=vec([0]*6+target(poly,7,42))
        F=mp.lu_solve(B,h)
        gerr=gcheck-mon
        ferr=bcheck*F-h
        ce=coef(gerr,5,1)+coef([ferr[i] for i in range(6,14)],7,42)
        return dict(coefficients=[mp.nstr(a,50) for a in F],
                    moments=float(max(mp.norm(ferr,mp.inf),mp.norm(gerr,mp.inf))),
                    poly=float(max(map(abs,ce))),
                    jets=float(max(abs(t)*m.factorial(i) for j in (ce[:6],ce[6:])
                                   for i,t in enumerate(j))))
    return dict(n=N,g=[mp.nstr(a,50) for a in C],cases=[test(w) for w in (L,saddle)])

def polynomial(l,g=G):
    def at(f,u): return f.subs(q,u)
    gp,lp=sp.diff(g,q),sp.diff(l,q)
    return sum(at(g,q-s*x)*at(l,q+s*x)+(y*y+z*z)*at(gp,q-s*x)*at(lp,q+s*x) for s in (1,-1))

def peaks(l):
    U=polynomial(l)
    axes=(q,x,y,z)
    work=sum(sp.diff(U,a)**2 for a in axes)/2
    P=sp.diff(G*l,q)
    J=sp.diff(G,q)*sp.diff(l,q)
    hess=[4*(P*sp.diff(P,q,2)+sp.diff(P,q)**2),
          4*P*(sp.diff(P,q,2)-4*sp.diff(J,q))+(2*sp.diff(P,q)-8*J)**2,
          8*P*sp.diff(J,q)+16*J**2]
    # At axis all dropped terms of order rho^3 make zero contribution.
    w0=work.subs({x:0,y:0,z:0})
    curv=[sp.diff(work,a,2).subs({x:0,y:0,z:0}) for a in axes]
    jet=[sp.diff(U,q,j).subs({x:0,y:0,z:0}) for j in range(5)]
    def value(pt):
        def sub(a): return str(a.subs(q,pt))
        return dict(q=pt,jet=list(map(sub,jet)),energy=sub(w0),curv=list(map(sub,curv)),
                    formula=list(map(sub,hess+[hess[2]])),rate=sub(sp.diff(w0,q)))
    return [value(i) for i in (-1,0,1)]

def read(d,g,l,point):
    # Compute d_s U along the axial ray before applying the closed expression.
    r,s=sp.symbols('r s')
    U=polynomial(l,g).subs({q:(s+r)/2,x:(s-r)/2,y:0,z:0},simultaneous=True)
    F=sp.lambdify([r,s],sp.diff(U,s),'numpy')
    H=g.subs(q,point)*sp.diff(l,q).subs(q,point+v)+l.subs(q,point)*sp.diff(g,q).subs(q,point+v)
    integ=lambda w,end:sp.integrate(sp.expand(w),(v,d,end))
    pred=integ(H**2,2*d)
    def gauss(n,h):
        a,b=np.polynomial.legendre.leggauss(n)
        w=float(d)
        samples=F(point+h,point+(a+3)*w/2-h)
        return w/2*(b @ (samples**2))
    ans=dict(exact=str(pred),base=[gauss(n,0.) for n in (10,20)],
             shifted=[gauss(20,h) for h in (.001,.0001,.00001)],
             first=str(H.subs(v,0)),reverse=str(integ((-H)**2,2*d)))
    return ans

def ambiguity():
    H=2*sp.diff(L,q).subs(q,1+v)+2*(1+v)
    A=v**3-sp.Rational(19,100)*v**2
    d=sp.Rational(1,8)
    def norm(w,end=2*d): return sp.integrate(sp.expand(w),(v,d,end))
    c=-2*norm(H*A)/norm(A*A)
    diff=(H+c*A)**2-H**2
    return dict(coefficient=str(c),whole=str(norm(diff)),part=str(norm(diff,3*d/2)))

def tube():
    # Dimensionless synthetic derivative weight on a core and a disjoint side strip.
    def window(sig):
        a=np.linspace(0,1,1025)[1:-1]
        F=np.exp(4-1/(a*(1-a)))
        weight=(F*(1-2*a)/(a*(1-a))**2)**2
        core=(sig*(a+.2)) @ weight/sum(weight)
        side=.01
        avg=(core+side*sig)/(1+sig)
        return dict(width=sig,mean=avg,bound=(1.2+side)*sig)
    return [window(s) for s in (1e-3,1e-4,1e-5)]

def single():
    # r constant behind a single pulse, or shifted by integral b_prime^2.
    u,w=np.polynomial.legendre.leggauss(120)
    b=np.exp(1-1/(1-u*u))
    shift=w @ ((2*u*b/(1-u*u)**2)**2)
    return dict(A=[0.,0.],B=[shift,shift],none=[0.,0.])

def compute():
    families=[(G,L,1),(G,saddle,1)]+[(4+q,10-q**2/2+i*q**3/6,0) for i in (-1,1)]
    return dict(inputs=[gram(n) for n in (48,64,96)],events=[peaks(l) for l in (L,saddle)],
                delay=[[read(sp.Rational(1,k),*f) for f in families] for k in (8,16)],
                ambiguity=ambiguity(),window=tube(),single=single())
