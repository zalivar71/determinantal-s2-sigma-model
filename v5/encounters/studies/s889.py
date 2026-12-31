from math import hypot,sqrt,cos,sin,pi,exp
from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jet(A,B):
    a,b=.6,.8
    C,D=sqrt(1-A*A),sqrt(1-B*B)
    J,V=(C+D)/2,(C-D)/2
    # n=e1, n_T=.8 e2, n_X=.6 e3
    mt=(.4*(A+B),.3*(A-B))
    mx=(.4*(A-B),.3*(A+B))
    return [1-b*J-a*mt[0],b*V+a*mx[0],
            hypot(mt[0]+mx[0],mt[1]+mx[1]),hypot(mt[0]-mx[0],mt[1]-mx[1])]

def compute_data():
    a=.6
    M=4*pi
    theta=2*pi/3
    L=M/(2*(1-cos(theta)))
    part=[L*(1-cos(theta)),a*L*(1-cos(theta))]
    phase=[cos(-x/2) for x in (M,M/2)]
    # closed form d(X*T), T=t+c X^2, -R <= X <= R
    R,t,c=1.5,.7,.09
    cut=[2*t*R+2*c*R**3]
    D=.08
    def reflect(y):
        return D-abs((y+D)%(4*D)-2*D)
    rank=[reflect(y+s*2*D) for y in (-.06,.02) for s in (-1,1)]
    f,rho,h=.1,.5,.8
    speed=[(f+s*2*D/h)/rho for s in (-1,1)]
    a,L,mu,W,tau=.6,1.2,.7,9.,600.
    bound=[(exp(-2*a*L)*mu/(2*L)-2*(1-exp(-2*a*L))/(a*tau)-W/tau)/2]
    return dict(jet=jet(.8,.3),zero=jet(0,.7),part=part,phase=phase,cut=cut,
                rank=rank,speed=speed,bound=bound)

replay_data = compute_data
