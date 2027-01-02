from pathlib import Path
from fractions import Fraction as rat
from math import comb, factorial, pi, sin, cos, exp, sqrt
from cmath import sqrt as root
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def rank(A):
    B=[list(map(rat,row)) for row in A]
    k=0
    for j in range(len(B[0])):
        i=next((i for i in range(k,len(B)) if B[i][j]),None)
        if i is None:
            continue
        B[k],B[i]=B[i],B[k]
        B[k]=[x/B[k][j] for x in B[k]]
        for i in range(k+1,len(B)):
            B[i]=[x-B[i][j]*y for x,y in zip(B[i],B[k])]
        k+=1
    return k

def ranks():
    angular=[]
    for q in range(-4,5):
        x,y=rat(1-q*q,1+q*q),rat(2*q,1+q*q)
        angular.append([x**i*y**(j-i) for j in (4,3) for i in range(j+1)])
    rows=[]
    for i in range(3):
        for j in (0,1):
            a=[int(l==i) for l in range(3)]
            c=[10+i,5-i,1]
            c[(i+1)%3]+=j
            cross=[c[(l+1)%3]*a[(l+2)%3]-c[(l+2)%3]*a[(l+1)%3] for l in range(3)]
            rows.append([-x for x in a+cross]+[0,1,0,0])
    rows.extend([[0]*6+x for x in ([0,1,0,0],[-1,0,3,0],[-1,0,6,0],[0,0,0,2])])
    return [rank(angular),rank(rows[:6]),rank(rows[:9]),rank(rows)]

def moments():
    out=[]
    n=9
    for a in (0,1,3):
        b=[comb(n,2*i)*rat(factorial(2*i)*factorial(a),4**i*factorial(i)*factorial(a+i))
           for i in range(n//2+1)]
        out.extend([float(max(abs((n-2*i)*(n-2*i-1)*b[i]-4*(i+1)*(i+a+1)*b[i+1])
                               for i in range(n//2))),float(b[0]-1)])
    return out

def limits():
    out=[]
    for j in (2,3,5):
        angle=2*pi/j
        d=abs(1-complex(cos(angle),sin(angle)))
        factor=max(abs(complex(cos(l*angle),sin(l*angle))-1)/(d*l) for l in range(1,11))
        out.extend([angle/d,angle/(2*d),factor])
    return out

def ramp(t):
    if t<=.25:
        return 0.
    if t>=.75:
        return 1.
    s=2*t-.5
    return 1/(1+exp(min(650,1/s-1/(1-s))))

def phase(t):
    if t<0:
        return 2-phase(-t)
    a=2*pi*ramp(t)
    return complex(cos(a),sin(a))

def trace(eps):
    angles=[cos((i+.5)*pi/24) for i in range(24)]
    def avg(t,r):
        return sum(phase(t+r*x) for x in angles)/len(angles)
    old=1
    error=step=residual=0.
    gap=2.
    for j in range(33):
        t=j/32
        r=eps
        for _ in range(5):
            r=eps*sqrt(abs(avg(t,r)))
        u=root(avg(t,r))
        if abs(old+u)<abs(old-u):
            u=-u
        step=max(step,abs(u-old))
        gap=min(gap,2*abs(u))
        residual=max(residual,abs(u*u-avg(t,eps*abs(u))))
        a=pi*ramp(t)
        error=max(error,abs(u-complex(cos(a),sin(a))))
        old=u
    return [abs(old*old-1),abs(old-1),gap,step,error,residual,abs(avg(0,.4)-1)]

def compute_data():
    lo=trace(.005)
    hi=trace(.01)
    return dict(moments=moments(),ranks=ranks(),limits=limits(),
                margins=[pi/2*(1-4*e)-2*.7-4*e for e in (.01,.02)],
                lo=lo,hi=hi,scale=[hi[4]/lo[4]])

replay_data = compute_data
