from pathlib import Path
import math as m
import cmath
from itertools import product
import json

p = Path(__file__).resolve().parents[1]
pi = m.pi

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def lifts():
    # Costs in sixths of a turn. A minimizer never needs more than
    # |2k-s| <= 3 increments after deleting opposing pairs.
    ns = list(product(range(-3,4),repeat=3))
    err = count = 0
    for a in product(range(-3,4),repeat=3):
        if sum(a)%6:
            continue
        s = sum(a)//6
        base = sum(map(abs,a))
        costs = [(s+sum(n), sum(abs(t+6*j) for t,j in zip(a,n))) for n in ns]
        for k in (-1,0,1,None):
            if k is None:
                est = base + (s%2)*(6-2*max(map(abs,a)))
                exact = min(c for d,c in costs if d%2==0)
            else:
                r = 2*k-s
                steps = sorted(min(6,6+2*t*(1 if r>0 else -1)) for t in a)
                est = base+sum(steps[:abs(r)])
                exact = min(c for d,c in costs if d==2*k)
            count += 1
            err = max(err,abs(est-exact))
    return count,err

def integral(f,a,b,tol):
    def split(a,b,l,c,r,S,tol,depth):
        h = (a+b)/2
        x,y = f((a+h)/2),f((h+b)/2)
        A,B = (h-a)*(l+4*x+c)/6,(b-h)*(c+4*y+r)/6
        if abs(A+B-S)<15*tol:
            return A+B+(A+B-S)/15
        if not depth:
            raise ValueError("quadrature")
        return (split(a,h,l,x,c,A,tol/2,depth-1)+
                split(h,b,c,y,r,B,tol/2,depth-1))
    l,c,r = f(a),f((a+b)/2),f(b)
    return split(a,b,l,c,r,(b-a)*(l+4*c+r)/6,tol,25)

def radial(lam,y,tol=2e-9):
    dirs = [cmath.rect(1,2*pi*i/3) for i in range(3)]
    def inv(t):
        return t/m.sqrt((2*pi)**2-t*t)
    b = [d*(1+1j*lam*inv(t)/3) for d,t in zip(dirs,y+[0.])]
    def edge(d):
        x,y,z = [d/r for r in b]
        def f(t):
            a,c,e = 1-t*x,1-t*y,1-t*z
            P = a*c*e
            D = -x*c*e-y*a*e-z*a*c
            u,v,w = t-x,t-y,t-z
            Q = u*v*w
            F = v*w+u*w+u*v
            return (2*(P.conjugate()*D).imag/(lam**2+abs(P)**2)
                    -2*(Q.conjugate()*F).imag/((lam*t**3)**2+abs(Q)**2))
        br = [0,1-4*lam,1-lam,1-lam/4,1]
        return sum(integral(f,a,c,tol/4) for a,c in zip(br,br[1:]))
    I = [edge(d) for d in dirs]
    return [I[0]-I[2],I[1]-I[2]]

def check_jet():
    err = 0.
    for a,b,c in [(0.5,-1.,2.),(2.,0.3,-0.8),(1.,2.,3.)]:
        g = [(a,0.),(0.,a),(b,c)]
        for sign in (-1,1):
            v = (sign*b,sign*c)
            M = [[float(i==j)+sum(r[i]*r[j] for r in g)-v[i]*v[j]
                  for j in range(2)] for i in range(2)]
            d = m.sqrt(M[0][0]*M[1][1]-M[0][1]*M[1][0])
            x,y = (M[1][1]*v[0]-M[0][1]*v[1])/d,(M[0][0]*v[1]-M[1][0]*v[0])/d
            e = m.sqrt(1+sum(i*i+j*j+(i*x+j*y)**2 for i,j in g)+x*x+y*y+
                       sum((i*l-j*k)**2 for h,(i,j) in enumerate(g) for k,l in g[:h]))-1
            err=max(err,abs(e-a*a-b*b-c*c),abs(-b*x-c*y+sign*(b*b+c*c)),
                    abs(x-v[0]),abs(y-v[1]))
    return err

def compute_data():
    count,err=lifts()
    phases=[[cmath.rect(1,i*2*pi*j/12) for j in range(13)] for i in (1,-1,0)]
    wind=[sum(cmath.phase(a.conjugate()*b) for a,b in zip(row,row[1:]))/(2*pi)
          for row in phases]
    target=[pi/2,-pi/3]
    defects=[]
    for lam in (0.03,0.01):
        obs=radial(lam,target)
        defects.append(max(abs(a-b) for a,b in zip(obs,target)))
    h=1e-4
    cols=[]
    for j in range(2):
        plus,minus=[radial(lam,[v+sign*h*(i==j) for i,v in enumerate(target)])
                    for sign in (1,-1)]
        cols.append([(a-b)/(2*h) for a,b in zip(plus,minus)])
    y=target[:]
    for _ in range(7):
        obs=radial(lam,y)
        y=[v+t-r for v,t,r in zip(y,target,obs)]
    out=radial(lam,y,2e-11)
    return dict(cases=count,lift_error=err,wind=wind,
                product_error=max(abs(a*b*c-1) for a,b,c in zip(*phases)),
                jet_error=check_jet(),sector_defects=defects,
                derivative=cols[0]+cols[1],adjusted=y,output=out)

replay_data = compute_data
