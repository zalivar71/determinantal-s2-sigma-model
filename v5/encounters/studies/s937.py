from pathlib import Path
import json
import sympy as s
p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def compute_data():
    Q=s.Rational
    a,b=Q(3,5),Q(4,5)
    out={}
    X,t,n=s.symbols('X t n')
    # Direct gradient variables at fixed laboratory coordinates.
    for y,key in ((Q(1,4),'positive'),(-Q(1,3),'negative')):
        z=-y-X
        V=a-b*z+t
        d=s.sqrt(1+z*z+n*n-V*V)
        w=(1+z*z+n*n-a*V)/d-b
        F=-(V-a)*z/d
        G=-(V-a)*n/d
        origin={X:0,t:0,n:0}
        terms=[w,F,-w.diff(X),-w.diff(t),-(F-b*w).diff(t),
               -(F-b*w).diff(X),-G.diff(n),-d.diff(t,2),-d.diff(t,X),
               -d.diff(X,2),-d.diff(n,2)]
        out[key]=[float(z.subs(origin)) for z in terms]
    # Local mode exp(v*tau) cos(k*Y1), longitudinal logarithmic derivative from (2).
    x=s.Symbol('x')
    y=Q(1,5)+x/7+x**2/9
    D=b-a*y
    S=D*(D**-2).diff(x)
    C=(1+y**2)*(D-b)/(D**2*(D+b))
    M=2/D
    lam=b*(1+y**2)/(D*(D+b))
    out['modes']=[]
    for v,k in [(2,1),(-1,3),(3,0)]:
        f=-(v*v*(1+y*y)/D**2+S*v+k*k)/(M*v)
        u=f+lam*v
        h=C*v*v+S*v
        P=h+k*k
        def at(z):
            return z.subs(x,0)
        first=at((h+2*k*k)*h*u)
        second=at((P*M*u*v).diff(x))+at(P*M*u*u*v)-2*at(P.diff(x)*M*u*v)
        out['modes']+=list(map(float,[at(u),at(P.diff(x)),first,second]))
    # Disk variable x=|Y|^2, area divided by pi.
    def lap(f):return 4*(x*f.diff(x)).diff(x)
    bump=(1-x)**5
    out['disk']=[float(s.integrate(f,(x,0,1))) for f in
                 (bump,lap(lap(bump)),lap(lap(bump))*x*x/64)]
    out['winding']=[]
    for A,B in ((a,b),(0,s.Integer(1))):
        for y in (Q(1,4),-Q(1,4)):
            d=B-A*y
            r=-y*d/(B+d)
            L=s.Symbol('L')
            v=y+L*r
            w=v*v/(B-A*v)
            out['winding']+=list(map(float,[r,w.subs(L,0),-w.diff(L).subs(L,0)]))
    P,G=s.symbols('P G')
    H=s.sqrt((1+P*P)*(1+G*G))
    out['launch']=[]
    for fun in (H-a*P-b,H.diff(P)):
        for y in (0,Q(1,10)):
            matrix=s.hessian(fun,(P,G)).subs({P:(a+b*y)/(b-a*y),G:-y})
            z=matrix.inv()*s.Matrix([Q(2,7),-Q(1,5)])
            out['launch']+=list(map(float,[matrix.det(),*z]))
    return out

replay_data = compute_data
