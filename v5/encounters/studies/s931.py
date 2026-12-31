from pathlib import Path
import json
import sympy as s

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def compute_data():
    a,u,g,h,t=s.symbols('a u g h t',real=True)
    b=s.sqrt(1-a*a)
    d=s.sqrt(1+t*t*(g*g+h*h)-(a-u*t*g)**2)
    w=(1+t*t*(g*g+h*h)-a*(a-u*t*g))/d-b
    def coeff(f):
        return s.diff(f,t,2).subs(t,0)/2
    def zero(f):
        return int(s.cancel(s.simplify(f))==0)
    checks=[zero(2*b*coeff(w)-h*h-(1+u*u/b**2)*g*g),
            zero(2*b*coeff(u*t*t*g*g/d-u*w)-u*((1-u*u/b**2)*g*g-h*h)),
            zero(b*coeff(u*t*t*g*h/d)-u*g*h)]
    m=s.symbols('m',real=True)
    S=s.sqrt(1-m*m)
    fy=1-3*m*m
    fr=-3*m*S
    # k=1, R=1. Br is multiplied by lambda.
    Bz=4*(fy**2-fr**2)
    Br=8*fy*fr
    dm=s.expand(-m*Bz-S*Br)
    dr=s.expand(S*(S*Bz-m*Br))
    P=s.integrate(dm,(m,-1,m))
    slopes=[int(zero(dr+4*P)),int(zero(s.diff(P,m)-dm))]
    roots=sorted(s.solve(P,m),key=float)
    turning=sorted(s.solve(dm,m),key=float)
    cuts=[-1]+turning+[1]
    flows=[s.integrate(-dm,(m,x,y)) for x,y in zip(cuts,cuts[1:])]
    out=sum(q for q in flows if q>0)
    norms=[s.integrate(f*f,(m,-1,1))/2 for f in (fy,fr)]
    # One example uses b=4/5, u=12/25 and d_star=1. Strip 2pi.
    v=s.Rational(12,25)
    b0=s.Rational(4,5)
    lam=s.sqrt(1-v*v/b0**2)
    cost=lam*((1+v*v/b0**2)*norms[0]/lam**2+norms[1])/(3*b0)
    rate=out*v/(8*b0)
    r,z=s.symbols('r z',positive=True)
    D=s.sqrt((1+r)*(1+z))
    static=zero(D*(3*(D-1)-(r+z+2*r*z)/D)-D*(D-1)
                -(s.sqrt(1+r)-s.sqrt(1+z))**2)
    # Unit time, mass dL d(angle in turns), L advances at constant speed.
    shift=s.Rational(1,20)
    low,high=s.Rational(2,5),s.Rational(1,2)
    delta=s.Rational(1,5)
    target=s.Rational(3,2)
    E1=shift
    E2=(target-s.Rational(1,2))*(high-low)
    bound=1-2*delta-E1/delta-E2/(target-1)
    actual=min(1-shift,1-delta)-delta-(high-low)
    values=dict(root=checks,derivatives=slopes,zeros=roots,turns=turning,
                flux=flows,means=norms,ratio=[cost,rate,cost/rate],static=[static],
                drift=[E1,E2,bound,actual])
    return {k:[float(x) for x in val] for k,val in values.items()}

replay_data = compute_data
