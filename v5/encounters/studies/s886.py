from math import sqrt,sin,cos,cosh,sinh,pi,asinh,log
import json
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    tau0,tau=1.6,2.4
    A=tau/tau0
    k,P,f=1.2,.43,.84
    g=k*sin(f)
    h=sqrt(1+g*g+P*P)
    V=P/h
    d=sqrt((1-V*V)*(1+g*g))
    radial=d/(1-V*V)
    angular=d/(1+g*g)
    rho=d+V*V*radial-1
    T=1-d
    Y=1-d+angular*g*g
    eta=.53
    c,s=cosh(eta),sinh(eta)
    rho_lab=c*c*rho+s*s*T
    flux=c*s*(rho+T)
    data={'jet':[rho,radial*V,T,Y],
          'edge':[flux-s*rho_lab/c,c*flux-s*rho_lab]}
    for name,l in [('across',k),('along',k/A)]:
        g=l*sin(f)
        h=sqrt(1+P*P+g*g)
        df=P/h
        dp=-P/tau-l*l*sin(f)*cos(f)/h
        dg=l*cos(f)*df-(g/tau if name=='along' else 0)
        dh=(P*dp+g*dg)/h
        data[name]=[(h-1)/tau0+A*dh,
                    2*A*A*((h*h-1)/tau+h*dh)]
    x=.76
    data['uniform']=[x*tau0*(asinh(A/x)-asinh(1/x)),1/sqrt(1+(A/x)**2)]
    def cut(lo,hi,sign):
        return sign*(sin(hi)-sin(lo))
    data['gate']=[cut(0,pi/2,1),
                  cut(0,pi/2,1)+cut(pi/2,3*pi/2,-1),
                  cut(0,pi/2,1)+cut(pi/2,3*pi/2,-1)+cut(3*pi/2,5*pi/2,1)]
    return data

replay_data = compute_data
