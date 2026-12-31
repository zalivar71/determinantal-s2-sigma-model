from pathlib import Path
import math
import cmath
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jet(e):
    a,b=.6,.8
    c=math.cos(.7*e)
    v,t=(a+b*b*.3*e)*c,b*.4*e
    g,l=b*(-.2)*e*c,-.5*e
    G2=g*g+l*l
    V2=v*v+t*t
    dot=v*g+t*l
    d=math.sqrt((1+G2)*(1-V2)+dot*dot)
    P=((1+G2)*v-dot*g)/d
    Z=((1+G2)*t-dot*l)/d
    J=-c*((1-V2)*g+dot*v)/(d*b)
    r=c*P-a/b
    w=(1+G2)/d-a*r-1/b
    F=(-P*g-Z*l-a*b*J)/b
    return [(r-.3*e/b)/e**2,(J-.2*e/b)/e**2,w/e**2,F/e**2,
            (r-a*w/b**2-.3*e/b)/e**2,(J-a*F/b**2-.2*e/b)/e**2]

def radial(l):
    a,b=.6,.8
    value=0.
    for sign,weight in [(-1,5/18),(0,4/9),(1,5/18)]:
        z=(1+sign*math.sqrt(.6))/2
        q=(z*l)**2+(1-z)**2
        r4=q*q+(2*z*l*(1-z))**2/3
        value+=weight*(1-z)*(-18+60*q-42*r4)
    m=a/b
    omega=m/math.sqrt(1-l*l)
    return a/b*(1-l*l)**3+m*value/(b*b*omega**2)

def tensor(l):
    h=[2/l**3,-(1-l*l)/l**3,-(1-l*l)/l**3]
    return [sum(h),*[3*x-sum(h) for x in h]]

def perm(k):
    def shift(x):
        return cmath.exp(-1j*k*x)
    A=shift(-.5)+shift(.5)
    C=shift(-.5)-shift(.5)
    return abs(A*shift(-1.5)+C*shift(1.5))**2-abs(C*shift(-1.5)+A*shift(1.5))**2

def compute_data():
    small=jet(.001)
    minus=jet(-.001)
    return dict(jet=[(x+y)/2 for x,y in zip(small,minus)],
                radial=[radial(x) for x in (.25,.8)],tensor=tensor(.6),
                swap=[perm(k) for k in (.4,1.5,0)],
                kernels=[(1/2-1/4)/(4*math.pi),-(1/2-1/4)/(4*math.pi)])

replay_data = compute_data
