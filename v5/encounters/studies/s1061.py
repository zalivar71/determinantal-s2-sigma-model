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
d=2.
C=(m/(2*pi))**1.5*np.exp(-3j*pi/4)*m/2
positions=np.array([d,-d,2*d,-2*d])
weights=np.array([[1.,1.,-1.,-1.],[1.,-1.,1.,-1.]])

class Probe:
    def __init__(self,n,r,k):
        x,w=leggauss(n)
        self.c=m*np.cos((x+1)*pi/2)
        self.w=w/2
        x,w=leggauss(r)
        self.r=(x+1)/4
        v=w*self.r**2*np.exp(-1/(1-(2*self.r)**2))
        self.v=v/v.sum()
        x,w=leggauss(k)
        self.time=(x+1)/2
        self.tw=w/2

    def jet(self,s,x):
        dist=x-positions
        u=np.abs(dist)
        h=np.array([-1.,1.])[:,None,None]
        r=u[None,:,None]+h*self.r
        t=np.sqrt(s*s-r*r)
        arg=t.reshape(-1,1)*self.c
        j=(np.cos(arg) @ self.w).reshape(t.shape)
        jp=(-(np.sin(arg) @ (self.w*self.c))).reshape(t.shape)
        def mean(v):
            return ((v[0]-v[1]) @ (self.v/self.r))/(8*pi*u)
        val=mean(j)
        vel=mean(jp*s/t)
        grad=(mean(-jp*r/t)-val/u)*np.sign(dist)
        return weights @ np.stack([val,vel,grad],axis=1)

    def measure(self,N,x):
        s=L*(N+.125)
        T=s+L
        P=C*(weights @ ((x-positions)**2))
        B=-2*C*(weights @ (x-positions))
        goal=abs(P)**2
        offset=abs(B)**2/(2*m*m)
        f,g,k=self.jet(T,x).T
        amp=-np.exp(1j*m*T)*(m*f+1j*g)*T**2.5
        raw=np.zeros(2)
        energy=np.zeros(2)
        grad=np.zeros(2)
        for u,w in zip(self.time,self.tw):
            for v,weight in ((u,u),(1+u,1-u)):
                f,g,k=self.jet(s+v*L,x).T
                raw+=w*weight*2*m/b*f*g
                grad+=w*weight*k*k
                if v<1:
                    energy+=w*(m*m*f*f+g*g+k*k)*(s+L/2)**5
        raw*=-2*m*b*T**6/5
        grad*=T**5
        out=[]
        for i in range(2):
            scale=goal[i]+offset[i]
            out.append([abs(amp[i]-P[i])/math.sqrt(scale),
                        goal[i]/scale,raw[i]/scale,energy[i]/scale,
                        offset[i]/scale,grad[i]/scale])
        return np.array(out)

def flux_test(n,radial):
    x,w=leggauss(n)
    r=(x[:,None]+1)/2
    z=x[None,:]
    wt=pi*r*r*w[:,None]*w[None,:]
    v=1-r*r
    phi=np.exp(1-1/v)
    u=-2*r/v**2
    dr=u*phi
    ddr=(u*u-2/v**2-8*r*r/v**3)*phi
    if radial:
        h=3*phi+r*dr
        grad=4*dr+r*ddr
        D=r*grad
        grad2=grad**2
        p=D+1.5*h
    else:
        h=r*z*phi
        p=D=phi+r*z*z*dr
        grad2=phi**2+2*r*z*z*phi*dr+r*r*z*z*dr**2
    pred=-m*b**3*np.sum(wt*p*p)
    out=[np.sum(wt*h),np.sum(wt*p*h),pred]
    for eps in (.02,.005,.00125):
        cos2=1-eps**2*h*h
        vel=(m+eps*p)/np.sqrt(1+(m+eps*p)**2+eps**2*grad2/cos2)
        d0=np.sqrt((1-vel**2)*(1+eps**2*grad2/cos2))
        flux=d0*eps*D/np.sqrt(cos2)/(1+eps**2*grad2/cos2)
        out.append(np.sum(wt*flux)/(eps**2*pred))
    return np.array(out)

def compute_data():
    lo=Probe(208,36,10)
    hi=Probe(272,52,16)
    data={}
    for radial in (True,False):
        aa=flux_test(104,radial)
        bb=flux_test(144,radial)
        data["shift"+str(int(radial))]=bb.tolist()+[float(max(abs(aa-bb)))]
    for n in (12,30,60):
        for x in (0,1):
            a=lo.measure(n,x)
            b0=hi.measure(n,x)
            for i,label in enumerate(('even','odd')):
                data[label+str(n)+'x'+str(x)]=b0[i].tolist()+[float(max(abs(a[i]-b0[i])))]
    return data

replay_data = compute_data
