from math import sqrt,sinh,cosh,exp,asinh,log
import json
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    p,s,tau=.47,.73,1.21
    x=cosh(3*s)+sqrt(1+p*p)*sinh(3*s)
    dx=3*(sinh(3*s)+sqrt(1+p*p)*cosh(3*s))
    A=x**(1/3)
    h=dx/(3*x)
    ddA=3-2*h*h
    data={'clock':[A,h,1-ddA+(tau*A*p/x)**2]}
    r=.34
    def integral(n):
        return (exp(-n*(s-r)/2)-exp(-n*(s+r)/2))/n
    data['triangle']=[integral(4),integral(6),sinh(r)*(tau*tau*integral(4)+2*integral(6))]
    m0=sinh(r)**2
    m1=m0*(cosh(r)-1)
    m2=2/3*m0*(4*cosh(r)**2-1)-2*m0-16/3*m1
    data['subtract']=[m0,m1,m2]
    u=.64
    data['scales']=[u**2,u**2*(u**2/2),8/3*u**2*(u**2/2)**2]
    z=.57
    data['cross']=[tau**2*(1-exp(z-t)) for t in (.51,z,.73)]
    def g(x):
        return x*max(0.,1-(x/.4)**2)**4
    data['direct']=[(g(t)-g(-t))/2 for t in [.2,s]]
    return data

replay_data = compute_data
