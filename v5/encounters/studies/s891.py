from math import sqrt,hypot,sinh,exp,log,pi
from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    t,p,x=1.2,.7,.41
    def budget(A):
        return 4*pi/3*(t*A*sinh(x+log(A)))**3*(hypot(1,p/A**3)-1)
    E,P=3.7,1.3
    beta=P/E
    z=.63/1.2**2
    g=z/sqrt(1-z*z)
    def cheap(r,d):
        ell=min(.5,d/(2*r))
        return 4*pi*(ell*r*r*d-r**3*ell**2)
    # affine shell in the flat radial calculation, two disjoint slopes
    theta=.9
    def price(r):
        return 4*pi/3*r**3*((.6**3-.4**3)+(.9**3-.7**3))*(hypot(1,theta/(.2*r))-1)
    r=.01
    n=64
    cost=n*price(r)
    old=1.8
    deficit=cost
    return dict(cone=[budget(1),budget(2),budget(4),pi*t**3*p**2*exp(3*x)/12],
                rest=[(E-beta*P)/sqrt(1-beta*beta)],
                dual=[g,hypot(1,g)-1],
                coarse=[cheap(.2,.8),cheap(2,.8)],
                shell=[price(r)/r**2,price(r/2)/(r/2)**2],
                count=[n*int(2*theta>1.3),n*int(theta>1.3),old-deficit+cost])

replay_data = compute_data
