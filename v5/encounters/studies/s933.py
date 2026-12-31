from pathlib import Path
import json
import sympy as sp

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def compute_data():
    t,s,A,B=sp.symbols('t s A B',real=True)
    r=(t-s)/2
    tail=sp.diff((A**2/r**4-2*B**2/r**6)/2,t,2)
    def zero(f):
        return int(sp.simplify(f)==0)
    old=[zero(tail-(5*A**2/r**6-21*B**2/r**8)/2),
         int(sp.limit(tail.subs(A,1)*t**6,t,sp.oo))]
    # Linearize the full scalar equation on a null jet.
    g=sp.diag(-1,1,1,1)
    n=sp.Matrix([1,-1,0,0])
    f,fp,eta=sp.symbols('f fp eta')
    vel=n*f+eta*sp.Matrix(sp.symbols('a:4'))
    M=sp.Matrix(4,4,sp.symbols('H:16'))
    Hess=fp*n*n.T+eta*M
    term=((g*vel).T*Hess*(g*vel))[0]/(1+(vel.T*g*vel)[0])
    lin=sp.diff(term,eta).subs(eta,0)
    op=[zero(lin-f*f*sum(M[i,j] for i in (0,1) for j in (0,1)))]
    # g at u=1+x is x^2(1-x)^2 for this quadrature only.
    x=sp.symbols('x')
    j=sp.integrate(sp.diff(x**2*(1-x)**2,x)**2,(x,0,1))
    u,v=sp.symbols('u v')
    # Z_v on the backwards ray with zero data, Z_u=0 after the strip.
    char=[float(j),float(-3+j),float(2*(-j/4))]
    # Hessian of a homogeneous wave with nonzero time-space coefficients.
    h=sp.Matrix([[6,1,2,-3],[1,4,3,7],[2,3,-2,1],[-3,7,1,4]])
    op.append(zero((g*h).trace()))
    free=[0,0]
    delay=[0,0]
    for i in range(1,4):
        for sign in (-1,1):
            plus=sp.eye(4)[:,0]+sign*sp.eye(4)[:,i]
            minus=sp.eye(4)[:,0]-sign*sp.eye(4)[:,i]
            C=(plus.T*h*plus)[0]
            free[0]+=2*(-C*j/4)
            # Directly translate the quadratic wave by -j/2 in t and z.
            pair=(u*minus+v*plus)/2
            q=(pair.T*h*pair)[0]/2
            shift=q.subs(v,v-j)-q
            delay[0]+=2*sp.diff(shift,v)
            delay[1]+=2*sp.diff(shift,u)
    def row(components):
        a,b=[sp.simplify(z/(6*j)) for z in components]
        return [float(a),float(b),float(b-a/2)]
    # One common affine derivative after a translated quadratic wave.
    X=sp.Matrix(sp.symbols('x:4'))
    move=sp.Matrix([3,5,7,9])
    probe=(plus.T*h*(X+move))[0]
    op.append(zero(probe-(probe.subs(dict(zip(X,X+minus)))+
                          probe.subs(dict(zip(X,X-minus))))/2))
    # Radial d'Alembert formula with Taylor data in an external layer.
    L=sp.symbols('L',positive=True)
    q=x-L
    old0=x*(1+2*q+3*q**2+4*q**3)
    old1=x*(5+6*q+7*q**2)
    space=sp.symbols('rho')
    wave=(old0.subs(x,t+space)-old0.subs(x,t-space)
          +sp.integrate(old1,(x,t-space,t+space)))/2
    center=sp.diff(wave,space).subs(space,0)
    shell=[int(center.subs(t,L).subs(L,5)),int(sp.diff(center,t,2).subs(t,L).subs(L,5))]
    # At t=5 inside radius 1 a compact radial perturbation in radius 2
    # supplies neither endpoint data nor velocity integral (odd extension).
    small=x*(1-x**2/4)**4
    shell.extend([int(sp.integrate(small,(x,-2,2))),int(5-1-2)])
    # Source estimate saturated for a space-independent forcing.
    forced=sp.integrate((L-x)*eta**6,(x,0,L))
    source=[zero(forced-L**2*eta**6/2),zero(sp.diff(forced,L)-L*eta**6)]
    return dict(tail=old,linear=op,characteristic=char,launch=row(free),
                shifted=row(delay),shell=shell,source=source)

replay_data = compute_data
