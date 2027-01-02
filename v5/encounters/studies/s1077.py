from pathlib import Path
import math as m
import cmath as cm
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

mi,mo=1.27,2.1
L=4.
pulses=(2.35,2.72)
c=1.36
h=.95
def bump(x):
    return m.exp(1-1/(1-x*x)) if abs(x)<1 else 0.

def field(x,side):
    if x<=0:
        return mi
    if x>=L:
        return mo
    u=x/L
    v=2*u-1
    a,b=m.exp(-1/u),m.exp(-1/(1-u))
    return mi+(mo-mi)*a/(a+b)+side*.32*v*bump(v)

def integral(x,side=1,n=4096):
    if x<=0:
        return mi*x
    v=min(x,L)
    return (x-v)*mo+v/n*m.fsum(field(v*(j+.5)/n,side) for j in range(n))

def exact(x,y,side=1):
    J=integral(x,side)
    return sum(cm.exp(-1j*(w*y+J/w)) for w in pulses)

def freq(w,M):
    return (w+M/w)/2

def roots(z):
    a,b,d,e=z
    det=a*d-b*b
    S=(a*e-b*d)/det
    P=(b*e-d*d)/det
    r=cm.sqrt(S*S-4*P)
    return (S-r)/2,(S+r)/2

def recover(z):
    return sorted(-cm.phase(v)/h for v in roots(z))

def inverse(i,o):
    r=(o[0]-i[0])/(o[1]-i[1])
    q=2*(r*i[1]-i[0])/(r*r-1)
    return q,r*q,q*(2*i[0]-q),q*(2*o[0]-q)

def experiment():
    def samples(T,offset):
        return [offset*exact((T+j*h)/2,(T+j*h)/2) for j in range(4)]
    i,o=recover(samples(-6,.73j)),recover(samples(10,1.3+.64j))
    w,v,a,b=inverse(i,o)
    err=max(abs(x-y) for x,y in zip((w,v,a,b),(*pulses,mi,mo)))
    C=sum(o)/sum(i)
    B=(o[1]-o[0])/(i[1]-i[0])
    def proper(k):
        return C*m.sqrt((k*k+mi-1)/(k*k+mo-1))
    u=(mo-mi)/(mo+mi)
    fake=max(abs((freq(q,mi)-u*(q-freq(q,mi)))/(1-u)-freq(q,mo)) for q in pulses)
    def real_mode(t,q):
        z=[m.cos((q+1/q)*(t+j*h)/2) for j in range(3)]
        return m.acos((z[0]+z[2])/(2*z[1]))/h
    null=max(abs(real_mode(-6,q)-real_mode(10,q)) for q in pulses)
    return [err,C,B,C/B,proper(.31),proper(8.),C*m.sqrt((mi-1)/(mo-1)),fake,null]

def inside():
    dx=.0001
    x,y=1.21,.38
    X=exact(x,y)
    Ht=(exact(x+dx/2,y+dx/2)-exact(x-dx/2,y-dx/2))/(2*dx)
    C=-(Ht/X).imag
    P=pulses[0]*pulses[1]
    M=P*(4*C/sum(pulses)-1)
    Hxy=sum(i*j*exact(x+i*dx,y+j*dx) for i in (-1,1) for j in (-1,1))/(4*dx*dx)
    eq=abs(Hxy+field(x,1)*X)
    kerr=0.
    for q in pulses:
        fx=(integral(x+dx)-integral(x-dx))/(2*dx*q)
        K=(q-fx)/2
        kerr=max(kerr,abs(freq(q,field(x,1))+K-q))
    return [eq,kerr,abs(M-field(x,1)),abs(X),abs(X-exact(x,y,-1)),
            abs(integral(L)-integral(L,-1)),abs(exact(L+1,y)-exact(L+1,y,-1))]

def spectrum(n,step,limit):
    # Fourier transform of an interval convolved with a smooth compact mollifier.
    xs=[(i+.5)/n for i in range(n)]
    weights=[bump(x) for x in xs]
    scale=m.fsum(weights)
    out=[(0.,1.5*step/(2*m.pi))]
    for j in range(1,round(limit/step)+1):
        q=j*step
        r=m.fsum(w*m.cos(q*x/4) for x,w in zip(xs,weights))/scale
        z=m.sin(.75*q)*r*step/(m.pi*q)
        out.extend(((q,z),(-q,z)))
    return out

def packet(R,spec):
    vel=[(q-freq(q,mi))/freq(q,mi) for q in pulses]
    v=sum(vel)/2
    ratio=mo/mi
    d=integral(L)/mi-ratio*L
    target=2*(c*R+(1-v)*d)/(v*(1+ratio)-ratio+1)
    def line(T,X,q):
        x=(T+X)/2
        y=(T-X)/2
        W=integral(x)/mi
        t=W+y
        z=W-y+c*R
        w=freq(q,mi)
        K=q-w
        if abs(z-t*K/w)>=R/2:
            raise ValueError('outside plateau')
        amp=0j
        for xi,weight in spec:
            r=xi/R
            a=m.hypot(K+r,m.sqrt(mi))
            amp+=weight*cm.exp(1j*r*z)*complex(m.cos(a*t),-w/a*m.sin(a*t))
        return amp*cm.exp(1j*K*z),cm.exp(1j*(K*z-w*t))
    bands=[]
    mod=0.
    err=0.
    for time,X in [(0.,-c*R),(target,0.)]:
        readings=[]
        for j in range(4):
            Z=0j
            for q in pulses:
                actual,ideal=line(time+j*h,X,q)
                err=max(err,abs(actual-ideal))
                Z+=actual
            readings.append(Z)
        mod=max(mod,max(abs(abs(z)-1) for z in roots(readings)))
        bands.append(recover(readings))
    i,o=bands
    a,b=inverse(i,o)[2:]
    return [err, max(abs(a-mi),abs(b-mo)),sum(o)/sum(i),(o[1]-o[0])/(i[1]-i[0]),mod]

def compute_data():
    s=spectrum(320,.25,960.)
    t=spectrum(512,.125,1440.)
    data=dict(ideal=experiment(),interior=inside())
    for R in (24,96,384,1536):
        data['width'+str(R)]=packet(R,t)
    data['refine']=[max(abs(x-y) for x,y in zip(packet(R,s),data['width'+str(R)]))
                    for R in (24,96,384,1536)]
    return data

replay_data = compute_data
