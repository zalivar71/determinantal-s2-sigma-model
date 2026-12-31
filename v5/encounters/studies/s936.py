from pathlib import Path
import math as m
import json
import sympy as sp

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def compute_data():
    d={}
    # Relative Hamiltonian in the exact equatorial subsector.
    p0,g,px,gx,dp,dg,dx,dy,a=sp.symbols('p g px gx dp dg dx dy a',real=True)
    w=sp.sqrt((1+p0**2)*(1+g**2))-a*p0
    v=w.diff(p0)
    j=w.diff(g)
    def X(f):
        return f.diff(p0)*px+f.diff(g)*gx
    def Z(f):
        return sum(f.diff(x)*u for x,u in zip((p0,g,px,gx),(dp,dg,dx,dy)))
    # k_t = -variation of time derivative, j_sens = variation(v*j)
    kt=-Z(v*X(j)+j*X(v))
    flux=Z(X(v*j))
    d['balance']=[int(sp.simplify(kt+flux))]
    # Pairing with a localized delay in 1D, nonconstant weight and both test components.
    x=sp.symbols('x')
    chi=(1-x*x)**2
    v,j=1+x,2-x
    Rq,Rp=x*x,x+1
    def integral(f):
        return float(sp.integrate(f,(x,-1,1)))
    d['bracket']=[integral(Rq*chi*v+Rp*(j*chi).diff(x)),
                  integral(chi*(v*Rq-j*Rp.diff(x))),
                  integral(chi*(v*Rq+j.diff(x)*Rp))]
    # Angle and momentum with their Laplacians, exact polynomial propagation.
    B,r=sp.symbols('B r',positive=True)
    L=sp.Matrix([[0,B**3,0,0],[0,0,1/B,0],[0,0,0,B**3],[0,0,0,0]])
    U=sum(((L*r)**i/sp.factorial(i) for i in range(1,4)),sp.eye(4))
    need_zero=U.diff(r)-L*U
    d['nilpotent']=[int(sum(abs(y) for y in need_zero)),int(sum(abs(y) for y in L**4))]
    c=sp.Rational(3,5)
    b=sp.Rational(4,5)
    a=sp.Rational(1,5)
    s=sp.Rational(1,2)
    D=sp.symbols('D')
    delta=sp.symbols('delta')
    beta=(1+(c/b+delta)**2)**(-sp.Rational(1,2))
    def entry(time):
        tab=U.subs({r:time,B:beta})*U.subs({r:D,B:b})
        return sp.simplify((c-a)*tab[0,2].diff(delta).subs(delta,0))
    L1,L2=entry(s),entry(2*s)
    for name,l1,l2 in [('constant',-2,-1),('cross',-sp.Rational(16,7),-1),('flat',0,0)]:
        d[name]=[float((l2*L2-l1*L1).subs(D,t)) for t in (0,1,2)]
    d['reading']=[float((s*(c/b+delta)*beta).diff(delta).subs(delta,0))]
    # The spatial derivative of the affine case with l2=-1+x.
    f=(L2-2*L1)/((1-a*c)/b-sp.sqrt(1-a*a))
    d['paths']=[float(f.subs(D,0)*u) for u in (-b/2,0,b/2)]
    # Initial momentum to angle, followed by the spatial derivative.
    def column(time):
        tab=U.subs({r:time,B:beta})*U.subs({r:D,B:b})
        return sp.simplify((c-a)/b*tab[0,1].diff(delta).subs(delta,0))
    j1,j2=column(s),column(2*s)
    d['flux']=[float(j2-z*j1) for z in (2,sp.Rational(9,4))]
    # Nonzero frequency: independently step the two linear oscillators.
    def mode(p,t,k,x,y):
        b=1/m.hypot(1,p)
        C,S=m.cos(b*t*k),m.sin(b*t*k)
        return (C*x+b*b*S*y/k,C*y-S*k*x/(b*b))
    d['mode']=[]
    for k in (.45,1.7,3.8):
        y=mode(.75,.8,k,1,0)
        def trial(dp):
            return mode(.75+dp,1.2,k,*y)[0]
        h=1e-5
        d['mode'] += [trial(0),(trial(h)-trial(-h))/(2*h)]
    # Global cancellation for a compact C2 weight in a single coordinate.
    psi=(1-x*x)**4
    sub=psi.diff(x,2).integrate(x)
    d['rim']=[float(sub.subs(x,j)-sub.subs(x,i)) for i,j in
              [(-sp.Rational(1,4),sp.Rational(1,4)),(sp.Rational(1,4),1),(-1,-sp.Rational(1,4))]]
    return d

replay_data = compute_data
