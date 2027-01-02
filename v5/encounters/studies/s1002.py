from pathlib import Path
import math as m
import cmath
import json

p=Path(__file__).resolve().parents[1]
a=0.6
b=m.sqrt(1-a*a)

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def tilted(delta):
    x=0.63
    f=m.sin(x)
    fp=m.cos(x)
    val=delta*f
    for _ in range(24):
        val=delta*m.sin(x-a*val)
    third=(6*f*fp**2-3*f**3)/6
    approx=delta*f-a*delta**2*f*fp+a*a*delta**3*third
    return abs(val-approx)

def cubic():
    def primitive(r,l):
        # local derivatives F'=cos r, G'=sin l
        A=0.5*l-0.25*m.sin(2*l)
        B=1.2-0.5*r-0.25*m.sin(2*r)
        return m.cos(r)*A-m.sin(l)*B
    h=1.e-4
    err=0.
    for r,l in ((0.37,0.22),(-0.2,0.85),(0.54,0.95)):
        v=m.fsum(i*j*primitive(r+i*h,l+j*h) for i in (-1,1) for j in (-1,1))
        ref=-4*(-m.sin(r)*m.sin(l)**2+m.cos(l)*m.cos(r)**2)
        err=max(err,abs(-v/(h*h)-ref))
    return err

def profiles():
    err=0.
    for k,j in ((-1.3,1.1),(2.2,-1.7),(1.,0.35)):
        data=[0.6+0.3j,-0.5+0.2j]
        signs=[1,-1]
        speeds=[-1j*sg*j*j/(2*k) for sg in signs]
        excess=sum(c*e for c,e in zip(data,speeds))
        corr=[sg*excess/(2j*k) for sg in signs]
        err=max(err,abs(sum(corr)),abs(excess-sum(1j*k*sg*z for sg,z in zip(signs,corr))))
        for sg,c,e,d in zip(signs,data,speeds,corr):
            def w(s):
                return cmath.exp(e*s)*(d+1j*sg*s*j**4*c/(8*k**3))
            s=0.8
            h=1.e-5
            dw=(w(s+h)-w(s-h))/(2*h)
            err=max(err,abs(-2j*sg*k*dw+j*j*w(s)+e*e*c*cmath.exp(e*s)))
    return err

def K(v,n=128):
    return m.fsum(m.cos(m.sqrt(v)*m.cos(2*m.pi*i/n)) for i in range(n))/n

def Kp(v):
    term=-0.25
    out=term
    for i in range(1,50):
        term*=-v/(4*i*(i+1))
        out+=term
    return out

def cone():
    error=0.
    for v in (0.25,1.25,6.25,16.0):
        h=0.0001
        error=max(error,abs(Kp(v)-(K(v+h)-K(v-h))/(2*h)))
    # Unit-mass constant test on [-1,1], sampled away from cone ends.
    def amplitude(delta):
        t=2/delta**2
        n=100
        return m.fsum((t-x)*Kp(delta**2*(t*t-x*x))
                      for x in (-1+(2*j+1)/n for j in range(n)))*delta**2/n
    return error,[abs(amplitude(d)) for d in (0.25,0.125,0.0625)]

def lab():
    err=0.
    for v,x,y in [(0.01,-0.01,0.02),(0.3,0.11,0.17),(-0.32,0.24,-0.07)]:
        C=1+a*v
        D=m.sqrt(1+x*x+y*y-v*v)
        t=(v+a)/C
        z=b*x/C
        r=b*y/C
        d=m.sqrt(1+z*z+r*r-t*t)
        q=t/d
        w=(1+z*z+r*r)/d-a*q-b
        S=-q*r
        J=-(t-a)*r/d
        err=max(err,abs(d-b*D/C),abs(w-b*((1+(x*x+y*y)/C)/D-1)),
                abs(J-b*b*S-a*b*b*y/(D*C)))
    return err

def moments():
    # Opposite longitudinal frequencies, real transverse Fourier data.
    total=base=spread=0.
    h=1.e-5
    s=1.2
    for k in (-1.25,1.25):
        for j in range(-30,31):
            x=j/10
            def mode(p):
                return 1j*k*m.exp(-p*p)*cmath.exp(-1j*s*p*p/(2*k))
            total+=abs((mode(x+h)-mode(x-h))/(2*h))**2
            base+=(2*x*k*m.exp(-x*x))**2
            spread+=(x*m.exp(-x*x))**2
    return abs(total-base-s*s*spread)/base,total/base

def compute_data():
    ker,leak=cone()
    err,ratio=moments()
    return dict(tilt=[tilted(d) for d in (0.08,0.04,0.02)],
                crossing=cubic(),profiles=profiles(),kernel=ker,leak=leak,
                lab=lab(),width_error=err,width_ratio=ratio)

replay_data = compute_data
