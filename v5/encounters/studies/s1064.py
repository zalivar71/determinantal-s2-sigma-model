from pathlib import Path
import math
import json
import itertools as it
import cmath
import sympy as sp

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def need(x,key):
    if not x:
        raise ArithmeticError(key)

def pairs(L):
    if not L:
        yield ()
    for i in range(1,len(L)):
        for rest in pairs(L[1:i]+L[i+1:]):
            yield ((L[0],L[i]),)+rest

def vectors(ds):
    return [(t,*(q*t*int(j==i) for j in range(3))) for i,t in enumerate(ds) for q in (1,-1)]

def B(x,y):
    return x[0]*y[0]-sum(a*b for a,b in zip(x[1:],y[1:]))

def total(X):
    return tuple(map(sum,zip(*X)))

def neg(x):
    return tuple(-a for a in x)

def prod(X):
    return sum(math.prod(B(i,j) for i,j in pairs0) for pairs0 in pairs(X))

def proof():
    a,b,t=sp.symbols('a b t',positive=True)
    w=a+b
    norm=(w*a*b)**2
    P=vectors([w,-a,-b])
    ldir=3*prod(P)
    hdir=0
    for i,j in it.combinations(range(6),2):
        rem=[x for k,x in enumerate(P) if k not in (i,j)]
        hdir-=sum(u*v for u,v in zip(P[i],P[j]))*prod(rem)
    H,L=hdir,ldir
    counts=[0]*4
    for i,j in it.combinations(range(1,6),2):
        A=[P[0],P[i],P[j]]
        R=[x for k,x in enumerate(P) if k not in (0,i,j)]
        x=total(A)
        q=sp.factor(B(x,x))
        row=0 if i==1 and j<4 else 1 if i==1 else 2 if i//2==j//2 else 3
        counts[row]+=1
        checkq=(4*b*w,4*a*w,-4*a*b,-2*(a*a+a*b+b*b))[row]
        need(sp.expand(q-checkq)==0,'denominator')
        v=sp.cancel(prod(A+[neg(x)])*prod(R+[x])/q)
        test=(-a*a*b*w*(a+4*b)*(3*a+4*b),-a*b*b*w*(4*a+b)*(4*a+3*b),
              a*b*w*w*(a-3*b)*(3*a-b),0)[row]
        need(sp.expand(v-test)==0,'row')
        L+=v
        # Both signed frequencies before reducing t^2 to |l|^2.
        d=x[0]
        r2=sum(y*y for y in x[1:])
        m=(t,*neg(x[1:]))
        J=prod(A+[m])*prod(R+[neg(m)])
        numer=sp.cancel(((d+t)*J.subs(t,-t)-(d-t)*J)/(2*t))
        H+=sp.cancel(numer.subs(t**2,r2)/q)
    need(sp.expand(H-L)==0 and sp.expand(H-6*norm)==0,'coefficient')
    values=[sp.cancel(X/norm) for X in (ldir,L,hdir,H)]
    need(values==[84,6,-48,6],'direct terms')
    return counts+list(map(int,values))

def census(ds):
    P=vectors(ds)
    terms=P+list(map(neg,P))
    extra=0
    for legs in it.combinations_with_replacement(terms,3):
        q=total(legs)
        if B(q,q)==0 and q not in terms and prod(list(legs)+[neg(q)])!=0:
            extra+=1
    resonant=[]
    for legs in it.combinations_with_replacement(terms,6):
        if any(total(legs)):
            continue
        u=tuple(legs.count(x)-legs.count(neg(x)) for x in P)
        if any(u):
            resonant.append(u)
    return [extra,len(resonant),sorted(set(sum(x) for x in resonant))]

def test():
    w,a,b=4,1,3
    ds=[w,a,b]
    J=[(a*a+2*b*b)/w**2,1.,2.]
    th=[.43,-.11,.22]
    eps=.027
    # Direct quadrature in the same periodic cube, accumulated plane by plane.
    def record(sign,n):
        data=[]
        for d,j,t in zip(ds,J,th):
            v=2*eps*math.sqrt(2*d*j)
            data.append([(v*math.sin(sign*t)*math.cos(x),-v*math.cos(sign*t)*math.sin(x))
                         for x in (2*math.pi*d*i/n for i in range(n))])
        E=Q=0.
        P=[0.,0.,0.]
        for row in it.product(*data):
            q=sum(t[0] for t in row)
            g=sum(t[1]**2 for t in row)
            E+=math.sqrt((1+q*q)*(1+g))-1
            Q+=q
            for i,t in enumerate(row):
                P[i]-=q*t[1]
        return [v/n**3 for v in (E,Q,*P)]
    r,u=record(1,32),record(-1,32)
    ref=record(1,48)
    bal=[abs(r[0]-u[0]),max(map(abs,r[1:]+u[1:])),abs(ref[0]-r[0]),ref[0]]
    def response(theta,js):
        L=sum(d*j for d,j in zip(ds,js))
        M=1+0j
        for d,j,t,sgn in zip(ds,js,theta,[1,-1,-1]):
            z=math.sqrt(j)*cmath.exp(1j*sgn*(t+d*(L+d*j)*.4))
            M*=z*z
        return -1.5*w*a*b*M.imag
    f=response(th,J)
    ctrl=response([-x for x in th],J)
    zero=response([0.,0.,0.],J)
    theta=2*(th[0]-th[1]-th[2])
    diff=abs(f+1.5*w*a*b*math.prod(J)*math.sin(theta))
    weights=[2*f*sum(i*m for i,m in zip(weight,(1,-1,-1))) for weight in (ds,[1,1,1])]
    ang=2*math.pi
    mean=max(abs(sum(cmath.exp(1j*ang*k*j/41) for j in range(41))/41)
             for k in range(1,4*w+1))
    return dict(balance=bal,phase=[f,ctrl,zero,diff],weights=weights,period=[mean])

def compute_data():
    return dict(proof=proof(),hit=census((4,1,3)),miss=census((7,1,3)),**test())

replay_data = compute_data
