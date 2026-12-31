from pathlib import Path
from fractions import Fraction as F
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def add(*terms):
    out={}
    for c,f in terms:
        for i,v in f.items():
            out[i]=out.get(i,0)+c*v
    return {i:v for i,v in out.items() if v}


def mul(f,g):
    return add(*[(v,{(i+a,j+b):w for (a,b),w in g.items()}) for (i,j),v in f.items()])


def diff(f,i):
    return {(a-(i==0),b-(i==1)):v*(a,b)[i] for (a,b),v in f.items() if (a,b)[i]}


X=[{(1,0):1},{(0,1):1}]
D=F(2)
u=F(7)
c=F(3,2)
H=[[(0,0,1),(1,1,-1)],[(0,1,1),(1,0,1)]]


def y(f,i,s):
    return add((1,mul(X[i],f)),((u-s)/(2*D),diff(f,i)))


def h(f,i,s):
    return add(*[(F(k,2),y(y(f,b,s),a,s)) for a,b,k in H[i]])


def transfer(f,i,t):
    # Derivative functional on quadratics, area one, mean t.
    return add((-c/(4*D),h(f,i,t-1)),(c/(4*D),h(f,i,t+1)))


def op(f,i,t,part=False):
    a=add(*[(k,mul(X[j],diff(f,l))) for j,l,k in H[i]])
    b=add(*[(k,diff(diff(f,j),l)) for j,l,k in H[i]])
    if part:
        return add((-c/(8*D**3),b))
    return add((-c/(4*D**2),a),(-c*(u-t)/(8*D**3),b))


def lap(f):
    return add(*[(1,diff(diff(f,i),i)) for i in range(2)])


def at(f,x=2,y=1):
    return sum(v*x**a*y**b for (a,b),v in f.items())


def measure(f):
    return F(at(f,2,1)-at(f,2,-1)-at(f,1,2)+at(f,1,-2),4)


def compute_data():
    rho={(2,0):F(1,2),(0,2):F(1,2)}
    f=mul(rho,rho)
    f=mul(f,f)
    j=mul(f,X[0])
    results=[]
    for i,t in [(0,2),(1,5)]:
        for q in (f,j):
            r=transfer(q,i,t)
            results.extend([len(add((1,r),(-1,op(q,i,t)))),
                            len(add((4*D,op(q,i,t,True)),(-1,lap(r)),(1,transfer(lap(q),i,t))))])
    def both(q,i):
        return transfer(transfer(q,i,2),1-i,5)
    mix=both(f,0)
    swapped=both(f,1)
    singles=[transfer(f,0,2),transfer(f,1,5)]
    values=[measure(add((1,f),(a,singles[0]),(b,singles[1]),(a*b,mix)))
            for a,b in [(1,1),(1,-1),(-1,1),(-1,-1)]]
    x=add((1,singles[0]),(1,singles[1]))
    values.extend([measure(singles[0]),measure(singles[1]),measure(mul(x,x))])
    lower=sum(abs(measure({(a,b):1})) for a in range(4) for b in range(4-a))
    even=sum(abs(measure({(a,b):F(1+(-1)**(a+b),2)})) for a in range(4) for b in range(4-a))
    return dict(operators=results,
                order=[str(at(mix)),str(at(swapped)),len(add((1,mix),(-1,swapped))),
                       len(add((1,both(j,0)),(-1,both(j,1))))],
                sectors=[str(v) for v in values+[lower,measure(X[1]),even]])

replay_data = compute_data
