from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
a=0.6
b=m.sqrt(1-a*a)

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def I(f,l=-1.,r=1.,n=512):
    h=(r-l)/n
    return h*(f(l)+f(r)+m.fsum((4 if j%2 else 2)*f(l+j*h)
                                for j in range(1,n)))/3

def bump(x):
    if abs(x)>=1:
        return 0.,0.,0.
    z=1-x*x
    v=m.exp(1-1/z)
    L=-2*x/z**2
    return v,v*L,v*(L*L-2/z**2-8*x*x/z**3)

def U(x):
    return bump(x)[0]

def P(x):
    return bump(x)[1]

def Q(x):
    return bump(x)[2]

def lengths():
    def A(x):
        return a+0.025*P(x+3)-0.02*P(x-3)
    def C(x):
        return m.sqrt(1-A(x)**2)
    def B(x):
        return I(lambda t:C(t)-b,0,x,1024)
    K=(B(-6)+B(6))/2
    err=abs(I(lambda x:A(x)-a,-5,5,2048))
    peak=0.
    for z in (-1.,-0.2,0.25,1.):
        for t in (3.,8.):
            r,s=C(z+t),C(z-t)
            h=2/(r+s)
            v=(r-s)/(r+s)
            if t==8:
                err=max(err,abs(h-1/b),abs(v),abs((B(z+t)+B(z-t))/2-K))
            else:
                peak=max(peak,abs(v))
    return err,peak,K

def one(g,sign):
    v=a-sign*b*g
    d=m.sqrt(1+g*g-v*v)
    q=v/d
    H=(1+g*g)/d
    return H,-q*g,q,H-a*q-b

def jets():
    err=0.
    for r in (-1,1):
        for scale in (0.025,0.065):
            def jet(x):
                return one(scale*P(x),r)
            W=I(lambda x:jet(x)[3])
            J=I(lambda x:jet(x)[1])
            delay=I(lambda x:(1-r*jet(x)[1]-b*jet(x)[0])/2)
            err=max(err,abs(J-r*W/b),abs(delay+W/b))
    return err

def shifted():
    offset=0.28
    def left(y):
        return I(lambda x:one(0.06*U(y-offset)*P(x),-1)[3])
    R=lambda y,z:0.06*U(y)*U(z)
    y=0.12
    h=1.e-5
    def shift(v):
        return -left(v)/b
    d=shift(y)
    d1=(shift(y+h)-shift(y-h))/(2*h)
    def momentum(x,moved):
        q=one(0.06*U(y)*P(x),1)[2]
        plus,minus=(shiftp,shiftm) if moved else (0.,0.)
        grad=(R(y+h,x-plus)-R(y-h,x-minus))/(2*h)
        return -q*grad
    shiftp,shiftm=shift(y+h)-d,shift(y-h)-d
    ref=-d1*I(lambda x:one(0.06*U(y)*P(x),1)[1])
    val=I(lambda x:momentum(x,True)-momentum(x,False))
    return val,abs(val-ref)

def triangle():
    z,s,center=0.25,4.,1.5
    values=[]
    errors=[]
    for ratio in (0.,2.):
        def G(x):
            return U(x-center)-ratio*U(2*(x-center))
        def inner(t):
            return I(lambda u:G(u+t),z-s+t,z+s-t,400)/2
        observed=I(inner,0,s,400)
        expect=I(lambda x:(x-z+s)*G(x)/4,z-s,z+s,1024)
        values.append(observed)
        errors.append(abs(observed-expect))
    return values,max(errors)

def coefficients(d):
    # Separable two-dimensional profiles. Second coordinate is unshifted.
    xx=I(lambda x:U(x)**2*2*U(x-d)*P(x-d))
    rev=I(lambda x:2*U(x)*P(x)*U(x-d)**2)
    yy=I(lambda y:U(y)**4)
    K=xx*yy
    C=I(lambda x:Q(x-d)*P(x))*I(lambda y:U(y)**2)
    C+=I(lambda x:U(x-d)*P(x))*I(lambda y:U(y)*Q(y))
    partial=I(lambda x:2*U(x)*U(x-d)*(P(x)*U(x-d)+U(x)*P(x-d)),-1.,0.)*yy
    return K,-C/2,abs(K+rev*yy),partial,abs(partial-U(-d)**2*yy)

def compute_data():
    e,v,k=lengths()
    moved,err=shifted()
    values,errT=triangle()
    coef=[coefficients(d) for d in (0.1,-0.1,0.)]
    return dict(longitudinal_error=e,pulse=v,translation=k,jet_error=jets(),
                transverse=moved,shift_error=err,triangle=values,triangle_error=errT,
                delay=[c[0] for c in coef],spreading=[c[1] for c in coef],
                incomplete=coef[0][3],edge_error=max(max(c[2],c[4]) for c in coef))

replay_data = compute_data
