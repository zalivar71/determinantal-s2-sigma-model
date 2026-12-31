from fractions import Fraction as F
from pathlib import Path
from math import comb
import json
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    d,p0=F(5),F(2)
    H=d*d+p0*p0
    r=H/(2*d)
    z=r-d
    A=8*d**4/H**3
    g=2*d/H-1/d
    C=A*(-2/d**2+12*p0**2/H**2)
    geo=[r,1-z/r,g,A]
    # split at a point with nonzero boundary derivative
    u,w=F(3,5),F(-2,3)
    split=[A*(w+g*u)**2,A*w*w+C*u*u]
    def ratio(i,j):
        a=(-1)**j*8*comb(j+2,2)
        c=-2*a+96*(-1)**(j-1)*comb(j+3,4)
        return F(c*comb(3+2*j+i-2,i-2),a*comb(1+2*j+i,i))
    series=[ratio(i,j) for i in [2,4] for j in [1,2]]
    def row(q):
        B=1+q*q
        return (8*q*(-36/B**4+216/B**5-240/B**6),
                8*q*(12/B**4+24/B**5-120*q*q/B**6))
    a,b=row(F(1,5))
    c,e=row(F(2,5))
    x,y=F(4,7),F(1,9)
    joint=[a*e-b*c,a*x+b*y,c*x+e*y]
    def diff(seq):
        while len(seq)>1:
            seq=[v-u for u,v in zip(seq,seq[1:])]
        return seq[0]
    filt=[diff([i**20 for i in range(22)]),diff([(-1)**i for i in range(22)])]
    return {k:[str(v) for v in group] for k,group in dict(geo=geo,split=split,
            series=series,joint=joint,filt=filt).items()}

replay_data = compute_data
