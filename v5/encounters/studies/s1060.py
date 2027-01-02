from pathlib import Path
import math
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

pi=math.pi
m,b=3/4,4/5
L=pi/m
C=(m/(2*pi))**3

class Probe:
    def __init__(self,n,r,k):
        x,w=leggauss(n)
        ang=(x+1)*pi/2
        self.c=np.cos(ang)
        self.w=-m**2/(4*pi**2)*np.sin(ang)**2*w*(pi/2)
        x,w=leggauss(r)
        self.r=(x+1)/2
        v=w*self.r**2*np.exp(-1/(1-self.r**2))
        self.v=v/v.sum()
        x,w=leggauss(k)
        self.time=(x+1)/2
        self.tw=w/2

    def jet(self,s):
        # radial datum f=0, f_s a compact bump of integral one; centre s>1
        t=np.sqrt(s*s-self.r**2)
        u=m*t[:,None]*self.c
        c=np.cos(u)
        y=c @ self.w
        dy=-m*(np.sin(u) @ (self.w*self.c))
        ddy=-m*m*(c @ (self.w*self.c**2))
        f=self.v @ y
        g=self.v @ (dy*s/t)
        h=self.v @ (ddy*(s/t)**2-dy*self.r**2/t**3)
        return f,g,h

    def measure(self,N,phase):
        s=L*(N+phase)
        amp=-3*C/(2*m*b*(s+L)**4)
        one=-3*C/(2*m*b*(s+L/2)**4)
        start=self.jet(s)[0]
        end=self.jet(s+L)[0]
        single=m/b*(end**2-start**2)/(L*one)
        total=corrected=loss=timing=0.
        for u,w in zip(self.time,self.tw):
            for v,weight in ((u,u),(1+u,1-u)):
                f,g,h=self.jet(s+v*L)
                lap=h+m*m*f
                dv=2*m/b*f*g
                total+=w*weight*dv
                corrected+=w*weight*(dv+(-4*m*m*f*g+2*g*lap)/(2*m*b))
                # w_s/(m b^2) integrated by parts against the triangular kernel
                density=b*(g*g+m*m*f*f)/2
                loss+=w*(-1 if v<1 else 1)*density/(L*m*b*b)
                f1,g1,_=self.jet(s+v*L*1.05)
                timing+=w*weight*(2*m/b*f1*g1)
        return [float(v) for v in (single,total/amp,corrected/amp,loss/amp,
                                    (corrected-loss)/amp,timing/amp)]

def compute_data():
    lo=Probe(224,40,12)
    hi=Probe(288,64,18)
    d={}
    for N in (8,24,48):
        for ph in (.25,.75):
            a=lo.measure(N,ph)
            c=hi.measure(N,ph)
            d['window%02d_%d'%(N,ph*100)]=c+[max(abs(x-y) for x,y in zip(a,c))]
    for key,sign in [('first',[1,1,1,-1]),('second',[-1,1,1,1]),('null',[1,1,-1,-1])]:
        a=sign[0]
        b0=sum(sign[1:])
        d[key]=[sum(x*x for x in sign),a+b0,(a+b0)**2,a*a+b0*b0,2*a*b0]
    return d

replay_data = compute_data
