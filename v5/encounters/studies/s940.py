from pathlib import Path
import math as m
import json
import mpmath as mp
p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def compute_data():
    d={}
    q=[1/5,-1/5]
    for i,a in enumerate((0.,.6,-.6)):
        b=m.sqrt(1-a*a)
        u=a/b
        sign=-1 if a<0 else 1
        v0=.25/m.sqrt(2)
        for j,ps in enumerate(([.25,-.25,0.,0.,0.],[0.,v0,-v0,v0,-v0],[0.]*5)):
            vs=[]
            work=moment=0.
            for f,arr in ((1,ps),(-1,q)):
                for t in arr:
                    t*=sign
                    dz=1+a*t
                    work+=dz*b*t*t/(1+a*t)
                    moment+=f*dz*(a+t)*t/(1+a*t)
            for x in ps:
                x*=sign
                for y in q:
                    y*=sign
                    def twice(t):
                        return u*(1+t*t)+2*t/b
                    def change(t):
                        return (1+u*twice(t))/(1+u*u)
                    jac=change(x)*change(y)
                    if min(change(x),change(y))<=0:
                        raise ValueError('coordinate')
                    v=(twice(x)*twice(y)+(1-x*y)**2)/jac-(1+u*u)
                    vs.append(v*jac)
            d['shape%d%d'%(i,j)]=[sum(vs),sum(vs[:2]),work,moment]
    for i,x in enumerate((1.,2.)):
        def number(k):
            return 1+x/(k*k+x)
        d['ratio%d'%i]=[number(1)/number(k) for k in (2,3)]+[number(1)*(1+x)]
    with mp.workdps(55):
        # Angular integral in x of cos^2 is pi.
        def om(t):
            return mp.pi*(mp.diff(lambda z:mp.cos(3*z),t)*mp.sin(2*t)
                          -mp.cos(3*t)*mp.diff(lambda z:mp.sin(2*z),t))
        d['pair']=[float(-4*(om(mp.pi/2)-om(0))/mp.pi)]
        for i,w in enumerate((8,32)):
            M=2
            om0=mp.sqrt(w*w+M*M)
            c=w/om0
            D=4/(1-c)
            def h(t):
                return (1-t*t)**3
            def wave(s,x,fun):
                return h(c*s-x)*fun(om0*s-w*x)
            def density(x):
                return sum((mp.diff(lambda s:wave(s,x,f),0)**2
                            +mp.diff(lambda y:wave(0,y,f),x)**2
                            +M*M*wave(0,x,f)**2)/2 for f in (mp.cos,mp.sin))
            def F(s,x):
                return wave(s,x,mp.cos)
            t=mp.mpf('.2')
            y=mp.mpf('.3')
            residue=mp.diff(lambda s:F(s,y),t,2)+M*M*F(t,y)-mp.diff(lambda z:F(t,z),y,2)
            # H0=2, R=1, d0=1. m=1, k^2=3.
            ip,iq=mp.mpf(1)/8,mp.mpf(2)/25
            T=D+3*(ip+iq)/8
            z=c*D-5*(iq-ip)/8
            U=T-z-iq+ip/4
            V=T+z-ip+iq/4
            d['pulse%d'%i]=list(map(float,[D,mp.quad(density,[-1,1]),residue,
                                            U-1,V-1,(V+U)/2-D,(V-U)/2-c*D]))
        for n in (4,8):
            def K(t,j):
                return mp.besselj(0,2*mp.sqrt((1+mp.mpf(j)/(2*n)+t)*(2+t)))/2
            def diff(f):
                return sum((-1)**(n-j)*mp.binomial(n,j)*f(j) for j in range(n+1))/2**n
            d['kernel%d'%n]=list(map(float,[diff(lambda j:K(0,j)),
                diff(lambda j:mp.diff(lambda t:K(t,j),0)),
                diff(lambda j:mp.cos(j*mp.pi)),mp.factorial(n)/(4*n)**n]))
    return d

replay_data = compute_data
