from pathlib import Path
import json
import sympy as s
from itertools import combinations

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

eta=s.diag(-1,1,1,1)
J=s.Matrix([[0,-1],[1,0]])
R=s.Rational

def zero(*args):
    for x in args:
        if s.simplify(x)!=0:
            raise ValueError(x)
    return [0]*len(args)

def rows(a,z,v):
    return s.Matrix([[0,0,0,s.sqrt(a)],[-v*s.sqrt(z),s.sqrt(z),0,0]])

def boost(u):
    g=1/s.sqrt(1-u**2)
    A=s.eye(4)
    A[:2,:2]=s.Matrix([[g,g*u],[g*u,g]])
    return A

def info(D):
    g=eta+D.T*D
    M=s.eye(2)+D*eta*D.T
    d=s.sqrt(-g.det())
    L=d*M.inv()
    K=D.T*L*J*D
    total=0
    spatial=0
    for i,j in combinations(range(4),2):
        m=K.extract([i,j],[i,j]).det()
        total+=m*eta[i,i]
        if i:
            spatial+=m
    F=-D.T*J*D
    zero(total-(M-s.eye(2)).det(),d*d-L.trace()*d+1-total,*list(K-K.T+L.trace()*F))
    Pi=L*D[:,0]
    return K,[total,spatial,d,L.trace(),d+D[:,0].dot(Pi),-D[:,1].dot(Pi)]

def compute_data():
    a,b,v=R(1,5),-R(1,10),2
    r=(1+a)/(1+b)
    D=rows(a,-b/(v*v-1),v)
    E=rows(-r*b,a/(r*(v*v-1)),v)
    K,A=info(D)
    P,B=info(E)
    D0=rows(a,R(1,8),R(1,2))
    K0,F=info(D0)
    _,T=info(D0*boost(R(1,2)))
    _,N=info(rows(a,R(1,8),1))
    L,C=info(D*boost(1/R(v)))
    agree=zero(*list(K-P),*list(L-boost(1/R(v)).T*K*boost(1/R(v))),A[2]+B[2]-A[3])
    _,dbl=info(rows(R(1,4),R(1,18),2))
    data=dict(pair=A,other=B,tilted=C,slow=F,rest=T,null=N,double=dbl,
              equal=[sum(agree),len(agree)])
    # Three samples with the same first derivative, explicit interior slope.
    x=s.symbols('x')
    poly=(x*(x-R(1,2))*(x-1))**2
    dpoly=s.diff(poly,x)
    zero(*[e.subs(x,u) for u in (0,R(1,2),1) for e in (poly,dpoly)])
    lo,hi=R(1,20),R(1,10)
    # P'=2 x(1/2-x)(1-x) (3x²-3x+1/2) on this interval.
    low=2*lo*(R(1,2)-hi)*(1-hi)*(3*hi**2-3*hi+R(1,2))
    delta=low/2
    data['snapshots']=[delta,hi-lo,poly.subs(x,hi)-poly.subs(x,lo)-delta*(hi-lo)]
    t=s.symbols('t',real=True)
    turn=s.atan(t)
    data['ray']=zero(s.diff(turn,t)-1/(1+t*t),
                     s.sqrt(1+t*t)*s.cos(turn)-1,s.sqrt(1+t*t)*s.sin(turn)-t)
    return {k:[float(z) for z in v] for k,v in data.items()}

replay_data = compute_data
