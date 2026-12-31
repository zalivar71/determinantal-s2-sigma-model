from math import sqrt,pi,exp
from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    a=.6
    b=sqrt(1-a*a)
    m=a/b
    L,h=6.,.12
    x=sqrt(2)-1
    e=.07
    V=a/sqrt(1+b*b*e*e)
    init=[(V-a)/(1-a*V),(sqrt(1+b*b*e*e)-1)/b]
    sign=[(1/m**2-8/(L**2*m**4))/b**2-1,2*h/m/b**2-1]
    direct=[1-4*x*x/(1-x*x)**2, a/(8*pi)*2*(2*pi)]
    def jet(u):
        P=a+b*b*u
        Q=-b*u
        d=sqrt(1+Q*Q-P*P)
        return [(1+Q*Q-a*P-b*d)/(d*u*u),-Q*(P-a)/(d*u*u)]
    # scaled tail via v=L/(L-r)-L/h, fixed moderate length
    def tail(y):
        total=0.
        for j in range(600):
            v=(j+.5)/24
            z=y+v
            total+=exp(-v-1/(4*z-2))*(1-1/z)**2*(y/z)**2/24
        return total
    return dict(init=init,sign=sign,direct=direct,jet=jet(.01)+jet(.001),
                tail=[tail(y) for y in (20,100,500)])

replay_data = compute_data
