from pathlib import Path
import math
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

pi=math.pi

def probe(n):
    x,w=leggauss(n)
    v=(1+x)*pi/4
    q=w*pi/4
    s,c=np.sin(v),np.cos(v)
    out={}
    for a in (.6,.9):
        M=.99
        d=np.sqrt(1-a*a*M*M)
        den=np.sqrt(1-(M*s)**2)
        J=2*M*M*(q @ (c*c/den))
        K=q @ (1/den)
        L=2*d*K/a
        vs=d/(a*den)
        measured=2*q @ np.sqrt((1-(a*M*s)**2)*(vs**2+(M*c/den)**2))
        pred=d*L+a*J
        out['branch'+str(int(a*10))]=[a*L,a*a*J/(1-d),pred-L,measured-pred]
        if a>.8:
            for turns in (1,3):
                diffs=[]
                errors=[]
                for eps in (.02,.005,.001):
                    val=count=0.
                    bounds=[0.,eps,10*eps,100*eps,pi/2]
                    bounds=sorted(set(min(pi/2,j) for j in bounds))
                    for lo,hi in zip(bounds,bounds[1:]):
                        t=lo+(hi-lo)*(1+x)/2
                        ds=d/(a*np.sqrt(1-(M*np.sin(t))**2))
                        sq=np.sin(t)**2+eps**2
                        rho=M*np.sqrt(sq)
                        du=M*np.sin(t)*np.cos(t)/np.sqrt(sq*(1-rho*rho))
                        angle=2*turns*eps*math.sqrt(1+eps**2)/sq
                        val+=(hi-lo)*w @ np.sqrt((1-(a*rho)**2)*(ds**2+du**2)+(rho*angle)**2)
                        count+=(hi-lo)*(w @ angle)/(2*pi)
                    diffs.append(val-pred)
                    errors.append(abs(count-turns))
                out['near'+str(turns)]=diffs+[max(errors)]
    a=.81
    err=loss=0.
    for M in (.26,.64,.97):
        J=2*M*M*q @ (c*c/np.sqrt(1-(M*s)**2))
        for ratio in (.02,.3,.85):
            m=M*ratio
            r=np.sqrt(m*m+(M*M-m*m)*s*s)
            D=1-a*a*r*r
            sq=(1-a*a*m*m)*(1-a*a*M*M)/D
            sq+=a*a*(M*M-r*r)*(r*r-m*m)/(r*r*D)+(a*m*M/r)**2
            err=max(err,max(abs(sq-1)))
            jm=2*q @ ((M*M-m*m)**2*s*s*c*c/(r*r*np.sqrt(1-r*r)))
            loss=max(loss,(J-jm)/(pi*m*M))
    out['dual']=[err,loss]
    # At both representative spatial dimensions integrate one cap and the normal weight.
    u0=math.asin(.8)
    t=(x+1)/2
    z=t*t*(3-2*t)
    deriv=6*t*(1-t)
    cap=w @ (np.sin(u0*z)*u0*deriv)/2
    mean=w @ ((1-t)*np.sin(u0*z)*u0*deriv)/(2*cap)
    out['caps']=[cap/(1-math.cos(u0)),mean,1+mean*.05,1+mean*.005]
    b=math.sqrt(1-a*a)
    r=1+.2*x
    out['tube']=[(w @ (r*(np.sqrt(1+e**2*(9/r**2-a*a))-b)))/(w @ r)-(1-b)
                 for e in (.1,.01,.001)]
    return {k:[float(x) for x in v] for k,v in out.items()}

def winding():
    phi=2*pi*(np.arange(256)+.25)/256
    result=[]
    for vel,speed in ((0.,.25),(0.,-.25),(.2,0.),(.2,-.25)):
        for t in (-.12,.12):
            z=.2*(np.exp(1j*phi)-1)+t*(vel+.4*speed)
            result.append(round(float(np.angle(np.roll(z,-1)/z).sum()/(2*pi))))
    return result

def compute_data():
    lo=probe(80)
    hi=probe(128)
    hi['refine']=[max(abs(a-b) for k in hi for a,b in zip(hi[k],lo[k]))]
    hi['cross']=winding()
    return hi

replay_data = compute_data
