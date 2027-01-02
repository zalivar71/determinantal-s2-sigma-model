from pathlib import Path
import math
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def bump(t):
    x=1-t*t
    y=np.exp(1-1/x)
    z=-2*t/x**2
    return y,y*z,y*(z*z-2/x**2-8*t*t/x**3)

def pieces(offset):
    return [(offset,1.,1.),(offset+4,2.,-.5)]

class Test:
    def __init__(self,n):
        self.x,self.w=leggauss(n)
        f,u,_=bump(self.x)
        self.I=float((15/16)*np.dot(self.w,f*u**2))
        self.pts=[-1.,1.,2.,6.,11.,13.,14.,18.]
    def pulse(self,R,y,offset):
        # Quantities b, Z and d_y b at complete traversal, scaled by R^4.
        b=z=by=short=0.
        for center,width,amp in pieces(offset):
            frac=min(1.,(y-center+width)/(2*width))
            if frac<=0:
                continue
            t=frac*(self.x+1)-1
            x=center+width*t
            h,hp,hpp=bump(t)
            h=h*amp
            hp=hp*amp/width
            hpp=hpp*amp/width**2
            weights=self.w*width*frac/4
            r=R+(x+y)/2
            r0=R+x
            w=(R/r)**4
            f=-4*h*hp**2-h**2*hpp
            g=6*h**2*hp
            k=-2*h**3
            b+=np.dot(weights,w*(f+(g+k/r)/r))
            by+=np.dot(weights,-w*(4*f+(5*g+6*k/r)/r)/(2*r))
            short+=np.dot(weights,w*(-2*h*hp**2+4*h**3/(3*r**2)))
            if frac<1:
                val,der,_=bump(np.float64((y-center)/width))
                end=amp*val
                short+=(R/(R+y))**4*end**2*(-amp*der/width+4*end/(3*(R+y)))/4
            log=np.log1p((y-x)/(2*r0))
            for j,term in enumerate((f,g,k),3):
                z+=np.dot(weights,-2/j*term*(R/r0)**4*r0**(4-j)*np.expm1(-j*log))
        return float(b),float(z),float(by),float(short)
    def integrate(self,end=None):
        left=self.pts[0]
        for right in self.pts[1:]+([end] if end is not None else []):
            hi=right if end is None else min(right,end)
            if hi>left:
                for x,w in zip(self.x,self.w):
                    yield left+(x+1)*(hi-left)/2,w*(hi-left)/2
            if end is not None and end<=right:
                return
            left=right
    def full(self,R):
        def all_y():
            yield from self.integrate()
            for u,w in zip(self.x,self.w):
                yield 18+(2*R+18)*(1+u)/(1-u),w*2*(2*R+18)/(1-u)**2
        f2=g2=fg=lost=proj=0.
        err=0.
        for y,w in all_y():
            g,_,gy,gs=self.pulse(R,y,0.)
            f,Z,_,fs=self.pulse(R,y,12.)
            err=max(err,abs(f-fs),abs(g-gs))
            f2+=w*f*f
            g2+=w*g*g
            fg+=w*f*g
            lost+=w*(f-g)**2
            proj+=w*Z*gy
        c=self.I**2*R/14
        return [float(v) for v in (f2/c,g2/c,fg/c,1-lost/f2,(-g2-2*fg)/f2,
                                   proj/c,abs(proj+fg)/c,err,lost)]
    def fixed(self,R,lost):
        T=math.isqrt(R)
        b=8.
        h=.25
        a0=2*T+b
        bare=direct=0.
        for y,w in self.integrate(a0):
            z,H,_,_=self.pulse(R,y,12.)
            r=R+y-T
            bare+=w*z*z
            direct+=w*(z*z+(z-H/r)**2)/2
        cut=bare-self.pulse(R,a0,12.)[1]**2/(2*(R+T+b))
        counts=0.
        for i in range(14,T):
            y=2*i+b
            r=R+i+b
            f=self.pulse(R,y+1,12.)[1]
            g=self.pulse(R,y+h,12.)[1]
            lo=y+h
            area=0.
            for x,w in zip(self.x8,self.w8):
                area+=w*self.pulse(R,lo+(1+x)*(1-h)/2,12.)[0]**2*(1-h)/2
            counts+=max(0.,area-f*f/(2*r)+g*g/(2*(r+h)))
        return [float(x) for x in (cut/(2*T*(self.I/2)**2),abs(cut-direct)/cut,
                                   lost/cut,counts/cut,(counts-lost)/cut)]
    def tune(self):
        R,eps=24.,.25
        def Q(a):
            val=0.
            for c,w,m in pieces(0.):
                r=R+c+w*self.x
                h,d,_=bump(self.x)
                amp=m+a if c==0 else m
                h=amp*h
                d=amp*d/w
                val-=w*np.dot(self.w,r*d/np.sqrt(1+eps**2*(-2*h*d/r**3+h*h/r**4)))
            return float(val)
        l,u=-.1,.1
        for _ in range(50):
            mid=(l+u)/2
            if Q(mid)>0:
                u=mid
            else:
                l=mid
        return [Q(0.),mid,Q(mid)]

def compute_data():
    lo=Test(80)
    hi=Test(128)
    hi.x8,hi.w8=leggauss(8)
    d={'tune':hi.tune()}
    for R in (1024,16384,262144):
        a,b=hi.full(R),lo.full(R)
        d['far'+str(R)]=a[:-1]+[max(abs(x-y) for x,y in zip(a,b))]
        d['fixed'+str(R)]=hi.fixed(R,a[-1])
    return d

replay_data = compute_data
