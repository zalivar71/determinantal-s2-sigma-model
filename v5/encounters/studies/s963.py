from pathlib import Path
import math as m
import json
import sympy as sp

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def jet(v,x,y,z):
    a=sp.Matrix([v,x,y,z]).applyfunc(lambda q:sp.Rational(str(q)))
    eta=sp.diag(-1,1,1,1)
    g=eta+a*a.T
    d=sp.sqrt(-g.det())
    t=eta-d*g.inv()
    j=t[:,0]+t[:,3]
    return [float(r) for r in (d,*j,1-t[3,3],t[0,3]+1,t[1,3],t[2,3])]

def simpson(f,a,b,n=512):
    h=(b-a)/n
    return h*m.fsum((1 if j in (0,n) else 2+2*(j%2))*f(a+h*j)
                    for j in range(n+1))/3

def compute_data():
    o=(0,0)
    a=(1.25,0)
    b=(.75,0)
    d={'skew':jet((.8,.5),(1,.2),(-.3,.7),(.4,1.3)),
       'parallel':jet((3,4),o,o,(3,4)),
       'side':jet(o,(.25,.25),(.5,0),o),
       'over':jet((1.1,0),o,o,(1,0)),
       'deg+':jet(a,b,o,(1,.5)),
       'deg-':jet(a,b,o,(-1,.5)),
       'standing':jet((1,0),o,o,(.5,0))}
    X,Y=sp.symbols('X Y')
    grad=sp.Matrix([1+Y,0,0,1])
    g=sp.diag(-1,1,1,1)+grad*grad.T
    inv=g.inv()
    acc=sp.solve((inv[0,0]*X+inv[1,1]*2+inv[2,2]*3).subs(Y,0),X)[0]
    tau=sp.sqrt(-g.det())*inv[3,3]
    d['start']=[float(acc),float(tau.diff(Y).subs(Y,0)*acc)]
    d['wall']=[simpson(lambda z:z/m.pi*m.sin(z)*m.cos(z),0,m.pi),
               simpson(lambda z:.5*m.sin(z)**2/m.pi,0,m.pi)]
    d['cut']=[simpson(lambda r:2*m.pi/(r*m.log(R)**2),R,R*R,1024) for R in (2,4,8)]
    def tilt(A):
        # Normalize the forward root of the original graph cone.
        u=(1-A)*(1+A)/(1+A*A)
        v=m.atanh(u)
        return [u,A*(m.cosh(v)+m.sinh(v)),A*A*(m.cosh(v)+m.sinh(v))**2]
    d['frame']=[z for A in (.25,1,3) for z in tilt(A)]
    # On a segment with V_962=-4/5, b=3/10, initial U=1 then U=0.
    def mass(u):
        j=(u+.8)/2
        mr=m.sqrt(1-u*u)/2
        t=jet(((mr+.3)-(u-.8)/2*(mr-.3)/j,0),o,o,((mr-.3)/j,0))
        return j*t[1]
    d['plateau']=[mass(1),mass(0),simpson(lambda r:2*m.pi*r*mass(1),0,4,8)]
    return d

replay_data = compute_data
