from pathlib import Path
import math as m
import json
import sympy as sp

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def compute_data():
    d={}
    P,Q,X=sp.symbols('P Q X')
    cases=[(sp.Rational(3,5),sp.Rational(4,5),1),
           (sp.Rational(3,5),sp.Rational(4,5),sp.Rational(41,16)),
           (sp.Integer(0),sp.Integer(1),2),
           (sp.Rational(3,5),sp.Rational(4,5),0)]
    for a,b,k2 in cases:
        m0=a/b
        M2=m0*m0+k2
        B=lambda x:m0*x*x+2*x/b
        A=lambda x:m0*B(x)
        u=1+A(P)/M2
        v=1+A(Q)/M2
        phase=lambda x:m0*(1+x*x)+2*x/b
        raw=sp.expand(phase(P)*phase(Q)+k2*(1-P*Q)**2-M2*u*v)
        alt=k2*(-2*P*Q+P*P*Q*Q+B(P)*B(Q)/M2)
        d.setdefault('identity',[]).append(int(sp.simplify(raw-alt)==0))
        d.setdefault('cross',[]).append(float(raw.coeff(P,1).coeff(Q,1)))
        # Two equal pieces at opposite slopes, integral against dV.
        integral=(raw.subs(Q,sp.Rational(1,8))+raw.subs(Q,-sp.Rational(1,8)))/u
        d.setdefault('projection',[]).extend(float(integral.subs(P,x))
                      for x in (0,sp.Rational(1,8),-sp.Rational(1,8)))
    # Exact unrotated algebraic test, k^2=2, I_Q=1/32, on opposite linear edges
    # h=U(1-U), P=U/8, or P=(1-U)/8 on [0,1].
    G=X**2/1024
    h=X*(1-X)
    coef=sp.integrate(G.diff(X)*h*h,(X,0,1))/8
    data=[]
    for r in (1,-1):
        for j in (1,-1):
            data+=list(map(float,[j*coef,j*r*coef]))
    d['directions']=data
    # Conservative Volterra and oscillatory remainder from l=r=4, |D|<=1, |D_U|<=1
    # Separate scalar check of the iterated upper bound, not a choice of physical slopes.
    l=4
    bound=(1/4+l*1.25)*sum(16.**i/m.factorial(i)**2 for i in range(40))*l
    d['series']=[bound,16.**40/m.factorial(40)**2]
    x,y=sp.symbols('x y')
    def term(z,j):
        return (-z)**j/sp.factorial(j)**2
    J=sum(term(x,j) for j in range(8))
    # Coefficients through order six
    d['kernel']=[int(sp.expand(x*J.diff(x,2)+J.diff(x)+J).coeff(x,j)) for j in range(7)]
    S=sum(term(x*y,j) for j in range(8))
    d['quiet']=[int(sp.expand(S.diff(x,y)+S).coeff(x,j).coeff(y,j)) for j in range(7)]
    d['quiet'].extend([float(S.subs({x:0,y:2})),float(S.subs({x:1,y:0}))])
    w=sp.Rational(5,7)
    ang=2*w
    M=sp.Matrix([[sp.cos(ang),-w*sp.sin(ang)],[-w*sp.sin(ang),-w*w*sp.cos(ang)]])
    d['pair']=[float(sp.trigsimp(M.det()))]
    return d

replay_data = compute_data
