"""Independent contraction on the retarded cone and integration by parts."""
import json
from pathlib import Path
import numpy as np

p=Path(__file__).resolve().parents[1]

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def bump(x):
    z=np.maximum(1-x*x,1e-10)
    f=np.exp(-1/z)
    w=2*x/z**2
    return np.array([f,-f*w,f*(w*w-2/z**2-8*x*x/z**3)])

def sample(n):
    z,w=np.polynomial.legendre.leggauss(n)
    intervals=[(1,2.25),(2.25,2.75),(2.75,3)]
    s=np.concatenate([(a+b+(b-a)*z)/2 for a,b in intervals])
    weights=np.concatenate([w*(b-a)/2 for a,b in intervals])
    f,df,d2=bump(s-2)
    h,dh,ddh=bump(4*(s-2.5))*np.array([1.,4.,16.])[:,None]
    lam=1000.
    H=np.diag([-2*lam,2*lam,0.])
    m,wm=np.polynomial.legendre.leggauss(4)
    ang=np.arange(12)*np.pi/6
    m,ang=np.repeat(m,12),np.tile(ang,4)
    omega=np.column_stack([np.sqrt(1-m*m)*np.cos(ang),np.sqrt(1-m*m)*np.sin(ang),m])
    wg=np.repeat(wm/24,12)
    Ho=omega @ H
    tang=np.sum(Ho*Ho,axis=1)
    along=np.sum(Ho*omega,axis=1)**2
    D=5*np.trace(H @ H)/12*(weights @ f)
    extra=5*np.trace(H @ H)/12*(weights @ h)*.001

    def tail(t,F=f,J=df):
        r=(t-s)/2
        return weights @ (F*J**2/r**4-(2/3)*F**3/r**6)

    def slope(t):
        r=(t-s)/2
        return weights @ (-2*f*df**2/r**5+2*f**3/r**7)

    def cone(t,offset=0):
        # sigma=t-offset, radial integration for the alternative independent start.
        sigma=t-offset
        r=(sigma-(s-offset))/2
        if min(r)<=0 or max(r)>sigma:
            raise ValueError('missing shell')
        wt=-df/r
        wr=df/r+f/r**2
        wtt=-d2/r
        wtr=d2/r+df/r**2
        wrr=-d2/r-2*df/r**2-2*f/r**3
        cubic=-wt*wt*wtt+2*wt*wr*wtr-wr*wr*wrr
        mixed=-(r*r*wrr)[:,None]*along-(r*wr)[:,None]*(tang-along+2*tang)
        return (.5*weights) @ (r*cubic),(.5*weights) @ (r*(mixed @ wg))

    k=(tail(10)+tail(14))/2
    first=tail(4)-k
    def locate(test):
        lo,hi=10.,14.
        for _ in range(50):
            mid=(lo+hi)/2
            if test(mid)>0:
                lo=mid
            else:
                hi=mid
        return (lo+hi)/2
    root=locate(lambda t:tail(t)-k)
    forecast=locate(lambda t:first+tail(t)-tail(4))
    probes=[]
    for t in (3.,4.,10.,root,14.,15.):
        T,M=cone(t)
        step=.00001
        if t==3.:
            initial=(-3*T+4*cone(t+.0001)[0]-cone(t+.0002)[0])/.0002
            fd=(-3*T+4*cone(t+step)[0]-cone(t+2*step)[0])/(2*step)
        else:
            fd=(cone(t+step)[0]-cone(t-step)[0])/(2*step)
        probes.append(dict(t=t,tail=tail(t),direct=T,mixed=M,rate=slope(t),fd=fd,
                           outgoing=cone(t,4) if t>=10 else None))
    return dict(n=n,D=D,kappa=k,relative=(tail(10)-tail(14))/D,root=root,
                forecast=forecast,initial=initial,extra=extra,other=tail(3.,f+.001*h,df+.001*dh)-extra-k,
                ceiling=(8*(6/np.e)**6+60*(5/np.e)**5+72*(4/np.e)**4)/3,
                probes=probes)

def precision(row):
    import mpmath as mp
    with mp.workdps(40):
        points=[]
        for i in range(-96,97):
            x=mp.tanh(mp.mpf(i)/24)
            z=1-x*x
            w=2*x/z**2
            f=mp.exp(-1/z)
            points.append((x+2,z/24,f,-f*w,f*(w*w-2/z**2-8*x*x/z**3)))
        k=mp.mpf(8000000)
        D=5*k/12*sum(w*f for s,w,f,j,a in points)
        values=[]
        for t in (10,row['root'],14):
            M=mp.mpf(0)
            T=mp.mpf(0)
            for s,w,f,j,a in points:
                r=(t-s)/2
                M+=w*k/30*(2*r*r*a-9*r*j-9*f)
                T+=w/2*((f*f*a+4*f*j*j)/r**4+6*f*f*j/r**5+2*f**3/r**6)
            values.append(float((D-row['kappa'])+M+T))
        return values

def compute():
    rows=[sample(n) for n in (64,128,256)]
    return dict(rows=rows,precise=precision(rows[-1]))
