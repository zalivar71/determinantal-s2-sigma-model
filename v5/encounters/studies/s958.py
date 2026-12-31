from pathlib import Path
from itertools import product
import json
import sympy as s

p = Path(__file__).resolve().parents[1]
I = range(4)
axes = s.eye(4)
t,x,y,z = [axes[:,i] for i in I]
l = t+z
g = s.diag(-1,1,1,1)
a,b,r = s.Rational(3,5),s.Rational(3,4),s.Rational(2,7)
O = s.zeros(4)
o = s.zeros(4,1)

def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False)+'\n'

def sq(u):
    return u*u.T

def pair(u,v):
    return u*v.T+v*u.T

def require(test):
    if not test:
        raise ValueError('incompatible identity')

def geometry(j1,j2,B,D):
    J = j1.row_join(j2).T
    P = J.T*J
    base = g-P
    M = (s.eye(2)+J*base.inv()*J.T).inv()
    require(M==s.eye(2)-J*g*J.T and M.is_diagonal() and M.is_positive_definite)
    K = [B/s.sqrt(M[0,0]),D/s.sqrt(M[1,1])]
    require(all((g*k).trace()==0 for k in K))
    # Unit sphere chart N=(u,v,sqrt(1-u^2-v^2)); the third Hessian at zero is -P.
    forms = K+[-P]
    def dd(i,j,k,m):
        return sum(h[i,k]*h[j,m]+h[i,m]*h[j,k] for h in forms)
    # First kind connection from first derivatives of the metric.
    def dg(i,j,k):
        return sum(K[n][i,k]*J[n,j]+K[n][j,k]*J[n,i] for n in range(2))
    connection = {(i,j):s.Matrix([(dg(h,i,j)+dg(h,j,i)-dg(i,j,h))/2 for h in I])
                  for i,j in product(I,repeat=2)}
    F = j1*j2.T-j2*j1.T
    C = s.zeros(4)
    scalar = 0
    peak = 0
    for i,j,k,m in product(I,repeat=4):
        direct = ((dd(i,m,j,k)+dd(j,k,i,m)-dd(i,k,j,m)-dd(j,m,i,k))/2
                  +connection[i,m].dot(g*connection[j,k])-connection[i,k].dot(g*connection[j,m]))
        shape = F[i,j]*F[k,m]+sum(h[i,k]*h[j,m]-h[i,m]*h[j,k] for h in (B,D))
        require(direct==shape)
        if i==k:
            C[j,m] += g[i,i]*direct
        scalar += g[i,i]*g[j,j]*g[k,k]*g[m,m]*direct**2
        peak = max(peak,abs(direct))
    require(C==F.T*g*F-B*g*B-D*g*D)
    return list(map(str,(J.rank(),max(map(abs,C)),peak,scalar)))

def screen():
    # Order L,W,1,2. The inverse metric equals the metric.
    h = pair(t,x)+sq(y)+sq(z)
    ell,beta = x,a*y
    F = ell*beta.T-beta*ell.T
    out = {}
    for mode in ('common','split'):
        v = (s.Rational(3,5)*a*y if mode=='common' else a*y)+r*ell
        U = pair(ell,v)
        V = pair(ell,s.Rational(4,5)*a*z) if mode=='common' else r*sq(t)
        require(U*h*U+V*h*V==F.T*h*F and (U*h).trace()==(V*h).trace()==0)
        require((V*t==o)==(mode=='common'))
        def R(i,j,k,m):
            return F[i,j]*F[k,m]+sum(q[i,k]*q[j,m]-q[i,m]*q[j,k] for q in (U,V))
        for i,j in product((2,3),repeat=2):
            curvature = h*s.Matrix([R(k,j,i,1) for k in I])
            require(curvature[1:,:]==s.zeros(3,1))
            J = ell.row_join(beta).T
            rhs = (J[:,i]*J[:,1].dot(J[:,j])-J[:,1]*J[:,i].dot(J[:,j])-J*curvature)
            require(rhs==s.Matrix([-beta[i]*beta[j],0]))
        out[mode] = [str((V*t)[0]),str(-a*a)]
    # Derivative of half the squared screen norm from the tensor equations.
    A,E,B,D,k = s.symbols('A E B D k',nonzero=True)
    u,v,w = s.Matrix([A,E]),s.Matrix([B,D]),s.Matrix([k,0])
    c = u.dot(w)/w.dot(w)
    du = u*u.T-c*pair(w,u)-sq(w)
    dv = -c*w*v.T+v*(u-c*w).T
    d = du*u+dv*v
    out['derivatives'] = [str(s.factor(d[1])),str(s.factor(d[0].subs(E,0)))]
    return out

def compute_data():
    H = r*(sq(t)+sq(z))
    D = r*pair(t,z)
    Q = sq(x)-sq(y)
    return dict(zero=geometry(o,o,H,D),one=geometry(b*t,o,H,D),
                time=geometry(b*t,a*x,a*b*pair(t,x),O),
                positive=geometry(a*x,a*y,H+a*a*Q,D),
                same=geometry(a*x,a*y,a*a*Q,O),
                null=geometry(l,a*x,a*pair(l,y),O),
                aligned=geometry(l,a*x,a*pair(l,x),O),
                free=geometry(o,o,Q,O),**screen())

replay_data = compute_data
