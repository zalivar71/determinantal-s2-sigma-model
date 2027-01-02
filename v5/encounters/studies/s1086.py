from pathlib import Path
import math as m
import json
from itertools import product

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def bump(n,c,r):
    for i in range(n):
        z=(2*i+1)/n-1
        g=1/(1-z*z)
        weight=m.exp(1-g)*2*r/n
        yield c+r*z,weight,-2*z*g*g*weight/r

def test(n,J):
    a=0.6
    b=m.sqrt(1-a*a)
    mass=a/b
    gamma=mass/(2*b)
    A=list(bump(n,1,.41))
    B=list(bump(n,1.3,.52))
    C=list(bump(n,2.4,.37))
    v1,v2=2.1,2.9
    # moments of l on A,C and of h on B and the late interval
    L,La,Lc,H,Hb,E=([0.]*(J+1) for _ in range(6))
    for s,c0,dc in C:
        for r,a0,da in A:
            l=s-r
            power=1.
            for k in range(J+1):
                L[k]+=a0*c0*power
                La[k]+=da*c0*power
                Lc[k]+=a0*dc*power
                power*=l
    for t,b0,db in B:
        for k in range(J+1):
            delta=((v2-t)**(k+1)-(v1-t)**(k+1))/(k+1)
            H[k]+=b0*delta
            Hb[k]+=db*delta
            E[k]+=b0*((v2-t)**k-(v1-t)**k)
    floor=gamma**2*L[0]*H[0]/2
    marks=[]
    errors=[0.,0.]
    ks=[0.,mass**2,2*mass**2,4*mass**2]
    for k2 in ks:
        def pair(X,Y):
            return m.fsum(gamma**2*(k2/4)**j*j/m.factorial(j)**2*
                          (X[j]*Y[j-1]+X[j-1]*Y[j]) for j in range(1,J+1))
        deriv=pair(La,H)+pair(L,Hb)
        silent=pair(L,E)-pair(Lc,H)
        value=0.
        for j in range(1,J+1):
            extra=0. if j==1 else (j-1)*(L[j]*H[j-2]+2*L[j-1]*H[j-1]+L[j-2]*H[j])
            value+=gamma**2*(k2/4)**j*j/m.factorial(j)**2*(2*L[j-1]*H[j-1]+extra)
        marks.append(value)
        for i,x in enumerate((deriv,silent)):
            errors[i]=max(errors[i],abs(value-x))
    slopes=[(marks[i]-marks[i-1])/(ks[i]-ks[i-1])/floor for i in range(1,len(ks))]
    # q=-p, from outside up to the centre of B integrate B' directly
    contact=-gamma**2*L[0]*sum(db for t,_,db in B if t<1.3)
    return marks,errors,slopes,[contact,abs(contact+gamma**2*L[0])]

def compute_data():
    lo=test(160,12)
    marks,errors,slopes,contact=test(320,20)
    errors.append(max(abs(x-y) for x,y in zip(marks,lo[0])))
    errors.extend(lo[1])
    counts=[0,0]
    for powers in product(range(5),repeat=3):
        if sum(powers)>4:
            continue
        def term(s):
            return m.prod(x**k for x,k in zip(s,powers))
        delete=sum((-1)**(3-sum(s))*term(s) for s in product((0,1),repeat=3))
        sign=sum(m.prod(s)*term(s) for s in product((-1,1),repeat=3))/8
        counts[0]+=int(delete!=int(min(powers)>0))
        counts[1]+=int(sign!=int(all(k%2 for k in powers)))
    return dict(marks=marks,errors=errors,slopes=slopes,contact=contact,counts=counts)

replay_data = compute_data
