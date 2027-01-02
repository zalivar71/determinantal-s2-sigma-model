from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

# Ascending polynomial coefficients in the indicated variable.
def times(a,b):
    v=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            v[i+j]+=x*y
    return v

def power(a,n):
    v=[F(1)]
    for _ in range(n):
        v=times(v,a)
    return v

def diff(a):
    return [i*x for i,x in enumerate(a) if i]

def prod(a,b):
    return sum(2*c/(i+1) for i,c in enumerate(times(a,b)) if i%2==0)

def poly(l):
    # P_l(z) by differentiation of (z^2-1)^l
    a=power([-1,0,1],l)
    for i in range(1,l+1):
        a=[c/(2*i) for c in diff(a)]
    return a

def response(l):
    # Re-expand P_l(1-s) and integrate each power in the defining integral.
    a=poly(l)
    u=[(-1)**i*sum(c*comb(j,i) for j,c in enumerate(a) if j>=i)
       for i in range(l+1)]
    k=[c/(i+3) for i,c in enumerate(u)]
    j=diff(k) or [F(0)]
    inside=sum(c*2**(i+1)/(i+1) for i,c in enumerate(times(j,j)))
    tail=8*sum(c*2**i for i,c in enumerate(k))
    outside=9*tail**2/(7*2**7)
    K=inside+outside
    return [K,K+j[0]/3,inside,outside,j[0]]

def angular(m,rows):
    # A^3=(1-z^2)^(3m/2) (3cos(m phi)+cos(3m phi))/4.
    norm=K=C=shift=shift_c=F(0)
    active=0
    for n,amp in ((m,F(3,4)),(3*m,F(1,4))):
        for l in range(n,3*m+1,2):
            v=poly(l)
            for _ in range(n):
                v=diff(v)
            a=prod(v,power([1,0,-1],(3*m+n)//2))
            b=prod(times(v,v),power([1,0,-1],n))
            weight=amp**2*a*a/b
            if weight:
                active+=1
            norm+=weight
            K+=weight*rows[l][0]
            C+=weight*rows[l][1]
            # cos(n*pi/(2*m)) is the real part of i^(n/m)
            cos=(1,0,-1,0)[(n//m)%4]
            shift+=cos*weight*rows[l][0]
            shift_c+=cos*weight*rows[l][1]
    direct=F(10,16)*prod(power([1,0,-1],3*m),[F(1)])
    return [K/norm,C/norm,(C-K)/norm,norm/direct,shift,shift_c,active]

def bumps(m):
    c=times(power([1,-1],m),[1,2])
    return [sum(cj*j**i for j,cj in enumerate(c)) for i in range(m+1)]+[sum(x**3 for x in c)]

def compute_data():
    rows=[response(l) for l in range(16)]
    d={'l%02d'%i:r for i,r in enumerate(rows)}
    for m in (1,5):
        d['m'+str(m)]=angular(m,rows)
        d['b'+str(m)]=bumps(m)
    return {k:[str(x) for x in v] for k,v in d.items()}

replay_data = compute_data
