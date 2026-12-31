from fractions import Fraction as Q
from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def deriv(indices,power=Q(-1,2)):
    # Take a singleton or contract its derivative with a second coordinate.
    if not indices:
        return Q(1)
    i,rest=indices[0],indices[1:]
    total=deriv(rest,power-1)
    for k,j in enumerate(rest):
        total+=(1 if i!=j else -1)*deriv(rest[:k]+rest[k+1:],power-1)
    return total*power*Q(2,3)

def det(x,y,z):
    return sum(x[i]*(y[i-2]*z[i-1]-z[i-2]*y[i-1]) for i in range(3))

def vec(j):
    return (Q(1),Q(1)/j**2,Q(1)/j**3)

def compute_data():
    D=(1,2,3)
    A=[deriv(D+(1,)*k) for k in range(5)]
    def mix(k):
        return deriv(D+(1,)*(k+1))-deriv(D+(1,)+(2,)*k)
    L2,L3=mix(2),mix(3)
    c=(-5*A[1],-7*L2/2,8*L3/6)
    H=Q(1,4)
    v=Q(1,100)
    # Centered translates of an even density.
    def moment(row):
        return (Q(1),sum(v+x*x for x in row)/len(row),
                sum(x**3+3*v*x for x in row)/len(row))
    F=moment((Q(0),))
    G=moment((H,-H))
    K=moment((2*H,-H,-H))
    a=det(F,G,K)
    t=det(vec(1),vec(2),vec(3))
    def coefficient(rows,prod=1):
        def read(j):
            return [prod*sum(r*b*u for r,b,u in zip(row,c,vec(j)))/j**6 for row in rows]
        return -det(read(1),read(2),read(3))
    values=dict(hand=a,temporal=t,shift=det(vec(Q(4,3)),vec(Q(7,3)),vec(Q(10,3))),
                base=coefficient((F,G,K)),mirror=coefficient((G,F,K)),
                even=coefficient((G,G,K)),drop=coefficient((F,G,K),0))
    B=((0,1,1),(1,0,1),(1,1,0))
    geom=dict(det=det(*B),kernel=sum(sum(Q(1,2)-(i==j) for i in range(3)) for j in range(3)),
              source=-sum(B[i][0]*B[j][0] for i,j in ((1,2),(2,1))))
    T,L=8192,8
    geom.update(cut=(T//4)**2-(T+4*L+2)**2+(T-3)**2,
                separation=2*(T-2)**2-(T+4*L)**2)
    return dict(A=list(map(str,A)),L=list(map(str,(L2,L3))),coeff=list(map(str,c)),
                values={k:str(n) for k,n in values.items()},geometry=geom_to_text(geom))

def geom_to_text(g):
    return {k:str(n) for k,n in g.items()}

replay_data = compute_data
