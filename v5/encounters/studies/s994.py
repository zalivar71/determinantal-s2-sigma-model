from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def fold(i,n):
    j=i%(2*n)
    return (j,1) if j<n else (2*n-1-j,-1)

def mass_test():
    n=100
    err=0
    before=after=common=loose=0
    for shift in (0,1,7,25,50):
        counts=[0]*n
        signs=[0]*n
        for i in range(2*n):
            j,sign=fold(i+shift,n)
            counts[j]+=1
            signs[j]+=sign
            if shift==50:
                x=abs(2*fold(i,n)[0]+1-n)
                y=abs(2*j+1-n)
                err=max(err,abs(y+x-n))
                before+=int(x<40)
                after+=int(y<40)
                common+=int(x<40 and y<40)
                loose+=int(x<60 and y<60)
        err=max(err,max(map(abs,signs)),max(abs(c-2) for c in counts))
    return [err,before,after,common,loose]

def tilt_test():
    # density in u proportional to 1 + u^2
    def eta(u):
        return (3*u+u**3)/4
    def inv(v):
        return 2*m.sinh(m.asinh(2*v)/3)
    err=0.
    flux=0.
    for i in range(201):
        u=(i-100)/100
        x=inv(eta(u))
        err=max(err,abs(x-u))
        flux=max(flux,abs((1+x*x)*4/(3+3*x*x)-4/3))
    b=.5
    k=b/4
    bias=abs(eta(k)-(eta(b)-eta(b-k)))
    return [err,flux,bias]

def speed_test():
    vmax=0.
    ratio=0.
    for j in range(-5,9):
        r=2.**j
        for c in (2.**-11,2.**-10):
            t=c*r
            p1=(1+(r+t)**2)**(-1.5)
            p2=(1+(r-t)**2)**(-1.5)
            ft=(p1-p2)/(2*r)
            fr=(p1+p2)/(2*r)-((r+t)*p1**(1/3)+(r-t)*p2**(1/3))/(2*r*r)
            v=abs(2*ft*fr/(ft*ft+fr*fr))
            vmax=max(vmax,v)
            ratio=max(ratio,v/c)
    return [vmax,ratio,120/512]

def tail():
    err=0.
    for r in (1,4,16,128):
        # two different variables for radial mass on [r,2r]
        def simp(a,b,f):
            n=256
            h=(b-a)/n
            return h/3*(f(a)+f(b)+m.fsum((2+2*(i%2))*f(a+i*h) for i in range(1,n)))
        x=simp(r,2*r,lambda s:s**4/(1+s*s)**3)
        y=simp(m.atan(1/(2*r)),m.atan(1/r),lambda u:m.cos(u)**4)
        err=max(err,abs(x/y-1))
    return [err,2*m.pi*(3*m.pi/32-1/4)]

def scale(k,j):
    q=2.**-j
    T=2.**k
    a=m.sqrt((64*T)**(2/3)-1)
    t=1.25*a
    h=q*T
    M=2*m.pi*(3*m.pi/32-1/4)
    d=h/16
    leak=8*m.pi/d+2*m.pi/(5*d**5)+2*m.pi/(3*T**3)
    e=(m.sqrt(T*m.sqrt(h))+m.sqrt(h)+2*a)/T
    s=max(0.,q-e)
    return [512*q, (128*t/q+2*t)*8/h, (h/32+h/8+2*a+2*T*q/8)/h,
            leak/M, (s*m.sqrt(1-s*s/4)-1000/m.sqrt(h))/q,
            q*q/t, t/(512*q), (512*q*h)/T]
def compute_data():
    return dict(fold=mass_test(),tilt=tilt_test(),speed=speed_test(),tail=tail(),
                long1=scale(150,24),long2=scale(180,26),short=scale(60,24))

replay_data = compute_data
