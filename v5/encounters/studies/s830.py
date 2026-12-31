import json
import math
from pathlib import Path

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, ensure_ascii=False, sort_keys=True, allow_nan=False, indent=2)+'\n'


def compute_data():
    # diagonal C; g, h and excess h-u.p-min(h-u.p)
    U,V=.25,-.45
    X,Y=.7,-.3
    h=math.sqrt(10+2*X**2+5*Y**2)
    g=-(.4*(5*.8+X*(.8*X+.3*Y))-.6*(2*.3+Y*(.8*X+.3*Y)))/h
    price=h-U*X-V*Y-math.sqrt(10*(1-U**2/2-V**2/5))
    # T=diag(2,3), A=(1,2), f=(1,-1)
    lam=(1/2-2/3)/(1/2+4/3)
    sigma2=(1-lam)**2/2+(-1-2*lam)**2/3
    d=dict(jet=[h,g,price],regular=[sigma2],radii=[],slopes=[],local=[],
           finite=[],mix=[],removed=[],zero=[])
    a,omega=.5,2.
    x,mean=.9,.25
    for ell in (x,-.25,-.75):
        rho=(1-a*ell)/(omega*math.sqrt(1-ell**2))
        D=(a-1/ell)/omega
        d['radii'].append(rho)
        d['slopes'].append(D)
        d['local'].extend((ell,(1-a*ell)/omega,(ell-a*ell**2)/omega))
        d['finite'].extend((ell/math.sqrt(1+1e-10),(ell-a*ell**2)/omega))
    for n in (.25,.75):
        d['mix'].extend((1.,mean,(1-a*mean)/omega,
                         (mean*(1-a*(x-n))-a*x*n)/omega))
        d['zero'].append(mean/omega)
    d['removed'].append((mean+.25)/(x+.25))
    return d

replay_data = compute_data
