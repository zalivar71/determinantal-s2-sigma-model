from math import sqrt,floor
from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    P,Q=.43,-.21
    d=sqrt(1+Q*Q-P*P)
    v=-P*Q/(1+Q*Q-d)
    wp=(-P*Q+d)/(1+Q*Q)
    wm=(-P*Q-d)/(1+Q*Q)
    t,r,J=5.,3.,1.4
    tau=sqrt(t*t-r*r)
    w=.72
    q=J*tau*(w-v)/(t-r*w)
    deriv=J*tau*(t-r*v)/(J*tau+q*r)**2
    jet=[1-v,1-wp,wm,wp]
    clock=[1-w*w+(w-1)**2,q,deriv,tau*sqrt(1-w*w)/(t-r*w)]
    b,h,c0,f=.004,.9,.038,.16
    k=floor(h/(b*(1/c0+1/f)))
    c=1/(h/(k*b)-1/f)
    period=b/c+b/f
    def advance(y,right):
        start=y/c if right else b/c+(b-y)/f
        s=(start+h)%period
        return s*c if s<=b/c else b-f*(s-b/c)
    cell=[k,c,period,(f*c-c*f)/(c+f),c/(c+f),
          advance(.001,True),advance(.003,False)]
    def speed(q):
        return (q*t+J*tau*v)/(J*tau+q*r)
    def rate(q):
        z=speed(q)
        return tau*sqrt(1-z*z)/(t-r*z)
    lengths=[rate(0), (f*rate(c)+c*rate(-f))/(c+f)]
    def slope(x):
        P=.7/x
        Q=-P-.4/x**2
        d=sqrt(1+Q*Q-P*P)
        one=((P+Q)**2+(d-1)**2)/(2*(1+Q*Q-d))
        return x*sqrt(one*(2-one))
    return dict(jet=jet,clock=clock,cell=cell,lengths=lengths,slope=[slope(x) for x in (10,100,1000)])

replay_data = compute_data
