from math import sqrt,sin,cos,atan,exp,log
import json
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def mul(A,B):
    a,b,c,d=A
    e,f,g,h=B
    return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h

def rot(x):
    return cos(x),-sin(x),sin(x),cos(x)

def gap(x):
    return 1,0,0,exp(-x)

def sign(A,s):
    a,b,c,d=A
    return a,s*b,s*c,d

def tr(A):
    a,b,c,d=A
    return a,c,b,d

def cross(a,b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]

def compute_data():
    t=atan(2)
    def main(k):
        return mul(rot(-t),mul(gap(5*k),rot(t)))
    B=main(1)
    A=mul(B,mul(rot(.13),gap(.27)))
    pairs=[mul(tr(sign(A,r)),mul(gap(.43),sign(A,l)))[0]
           for l in (1,-1) for r in (1,-1)]
    g=2*log(abs(B[2]/B[0]))
    def G(k,x):
        M=main(k)
        return exp(-k*x/2)*abs(M[2]/M[0])
    h=1e-5
    switch=[G(1,g-.12),G(1,g+.12),(log(G(1+h,g))-log(G(1-h,g)))/(2*h)]
    D=(3,2j,1j,-1/3)
    u=(.6,.8j)
    v=(.8j,.6)
    row=[v[0].conjugate()*D[i]+v[1].conjugate()*D[i+2] for i in (0,1)]
    y=exp(2)
    M=mul(rot(.42),(y,0,0,1/y))
    N=mul((1/y,0,0,y),rot(-.42))
    NM=mul(N,M)
    window=[sum(abs(x)**2 for x in row),sum(x*x for x in NM)/y**4,
            mul((y,0,0,1/y),(y,0,0,1/y))[0]/y**2]
    n=(.6,.8,0)
    E=(0,0,1)
    F=cross(n,E)
    C,S=.8,.6
    U=cross(n,[C*x for x in E])
    V=cross(n,[-S*x for x in F])
    K=[(.6*a-.2j*b)*s/2 for a,b,s in zip(U,V,(1,1,-1))]
    return dict(block=list(B),pairs=pairs,switch=switch,window=window,
                frame=[x.real for x in K]+[x.imag for x in K])

replay_data = compute_data
