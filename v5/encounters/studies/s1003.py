from pathlib import Path
import math as m
import cmath
import json

p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def profile(x,s,g,c):
    a=1+1j*g*s
    v=cmath.exp(-0.5*g*(x-c)**2/a)/cmath.sqrt(a)
    return v,-g*(x-c)*v/a

def fields(x,s,h):
    v,vx=profile(x,s,1.,0.)
    w,wx=profile(x,s,3.,2*h/3)
    scale=m.exp(-h*h/3)
    w*=scale
    wx*=scale
    R=-2*(v.conjugate()*w).imag
    P=(v.conjugate()*wx-w.conjugate()*vx).real
    return R,P,abs(v)**2,abs(wx)**2,abs(w)**2,abs(vx)**2

def integrate(s,h):
    n=1600
    step=32/n
    sums=[0.]*14
    for j in range(n+1):
        x=-16+j*step
        weight=(1 if j in (0,n) else (4 if j%2 else 2))*step/3
        r,p1,l,wd,w,vd=fields(x,s,h)
        mask=.95+.05*min(1,max(-1,x/12))
        row=(r,x*r,x*x*r,p1,x*p1,l,mask*p1,mask*l,(1-mask)*l,(1-mask)*wd,
             (1-mask)*w,(1-mask)*vd,x*x*l,p1*float(abs(x)<.75))
        for i,v in enumerate(row):
            sums[i]+=weight*v
    r,r1,r2,total,moment,mass,part,kept,t1,t2,t3,t4,var,small=sums
    k=m.sqrt(m.pi/2)*m.exp(-h*h/2)
    I=h*k
    M=(h*h-1)*k/2
    err=max(abs(r),abs(r1-s*I),abs(r2-2*s*M),abs(I-total),abs(M-moment),
            abs(mass-m.sqrt(m.pi)),abs(var/mass-(1+s*s)/2))
    bound=m.sqrt(t1*t2)+m.sqrt(t3*t4)
    return err,part,kept/mass,bound-abs(total-part),total,small

def straight(c,h):
    n=1024
    step=(8-c)/n
    return step/3*m.fsum(fields(c+j*step,0,h)[1]*
                         (1 if j in (0,n) else (4 if j%2 else 2))
                         for j in range(n+1))

def compute_data():
    h=.001
    tests=[integrate(s,h) for s in (0.,.5,1.,2.)]
    centered=[integrate(s,0.) for s in (0.,.5,1.,2.)]
    d=1.e-5
    err=init=0.
    for s in (0.,.3,1.1):
        for x in (-1.2,-.25,0.,.38,1.):
            r1=fields(x,s+d,h)[0]-fields(x,s-d,h)[0]
            p1=fields(x+d,s,h)[1]-fields(x-d,s,h)[1]
            err=max(err,abs((r1+p1)/(2*d)))
            init=max(init,abs(fields(x,0.,h)[1]+2*(x-h)*m.exp(-x*x-(x-h)**2)))
    c=-1.25
    return dict(local=err,initial=init,moments=max(x[0] for x in tests+centered),
                centered=max(abs(x[4]) for x in centered),
                bound_margin=min(x[3] for x in tests+centered),
                full=[x[4] for x in tests],weighted=[x[1] for x in tests],
                kept=[x[2] for x in tests],narrow=[x[5] for x in tests],
                straight=[straight(c,h),straight(-4.,h)],
                straight_error=abs(straight(c,0)+.5*m.exp(-2*c*c)))

replay_data = compute_data
