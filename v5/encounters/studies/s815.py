from pathlib import Path
from fractions import Fraction as Q
import json
p=Path(__file__).resolve().parents[1]

def encode(x):
    return json.dumps(x,ensure_ascii=False,indent=2,sort_keys=True)+'\n'

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))

def scale(c,x):
    return tuple(c*t for t in x)

def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))

def minus(x,y):
    return plus(x,scale(-1,y))

def triple(x,y,z):
    return dot(x,cross(y,z))

def compute():
    A=(1,0,0)
    B=(0,1,0)
    C=(Q(2,7),Q(3,7),Q(6,7))
    E=(C[0],C[1],-C[2])
    a,b=Q(3,5),Q(4,5)
    def signal(l,r,t,curve=1):
        # psi(0)=1 for A,B and 0 for C. Delta psi(0)=6*curve on C.
        DU=scale(Q(-1,2),A)
        DF=scale(Q(-l,2),B)
        Dp=scale(-3*curve,plus(scale(r,C),scale(t,E)))
        S=scale(-a*b,DU)
        curl=scale(-1,cross(Dp,DF))
        return dot(S,curl)
    marks=dict(unit=dot(C,C),apart=triple(minus(B,A),minus(C,A),minus(E,A)),
               hand=triple(A,B,minus(C,E)),outside=min(x[0]+x[1] for x in (A,B,C,E)))
    cases=dict(base=signal(1,1,-1),mirror=signal(1,-1,1),even=signal(1,1,1),
               internal=signal(-1,-1,1),drop=signal(0,1,-1),shape=signal(1,1,-1,-1))
    # Surface traction of a diagonal quadratic stress at x=r*nu.
    r=Q(2,3)
    v=(1,-2,3)
    M=((1,2,-1),(0,-2,3),(4,1,-1))
    P=tuple(3*vi*Q(1,3) for vi in v)
    # J/V = -3 <nu cross T nu>. Only cross terms j!=i remain.
    J=(0,0,0)
    axes=(A,B,(0,0,1))
    for i in range(3):
        for j in range(3):
            if i!=j:
                J=plus(J,scale(3*r*r*M[i][j]*Q(1,15),cross(axes[j],axes[i])))
    translated=minus(J,cross((3,4,-2),P))
    ball=dict(P=P,J=J,shifted=translated,value=5*dot(P,J)/r**2,
              shifted_value=5*dot(P,translated)/r**2)
    return dict(marks=marks,cases=cases,ball=ball)

def display(x):
    if isinstance(x,dict):
        return {key:display(val) for key,val in x.items()}
    if isinstance(x,tuple):
        return [str(v) for v in x]
    return str(x)

def compute_data():
    return display(compute())

replay_data = compute_data
