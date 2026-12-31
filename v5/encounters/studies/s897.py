from fractions import Fraction as F
from pathlib import Path
import math,json
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    def cross(x,y):
        return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    x=[1,2,-1]
    n=[1,0,0]
    p0=[0,3,-2]
    G=[[0,1,1],[0,2,-3],[0,-1,0]]
    v=[-2,1,-1]
    w=[1,-1,3]
    lam=[1,-3,1]
    S=[-dot(g,p0) for g in G]
    sums=[dot(S,v)+dot(w,cross(x,S))+dot(lam,cross(n,p0))]
    n=[F(12,13),F(3,13),F(4,13)]
    D=cross([1,0,0],n)
    p1=[3*x for x in D]
    ang=[-dot([2*x for x in D],p1),cross(n,p1)[0]]
    # C=diag(4,1), M=2
    Y=F(6,5)
    root=F(4,5)
    ps=2*Y/(4*root)
    h=2/root
    price=[ps,h,h-ps*Y,F(2)-h+Y*ps]
    sphere=[4*(F(1)-F(2,3)+F(1,5))]
    # two disjoint pieces with capacities 3 and 5
    delta=F(7,3)
    split=[delta*3/8,delta*5/8]
    cost=[split[0]**2/6+split[1]**2/10,delta**2/10]
    R=256.
    exp=.5
    U=R/4
    bands=[(U**exp-1)/(R**exp-1),math.log(U)/math.log(R),
           (math.sqrt(R)**exp-1)/(R**exp-1),math.log(math.sqrt(R))/math.log(R)]
    return {key:[str(z) for z in g] for key,g in dict(sums=sums,ang=ang,
             price=price,sphere=sphere,cost=cost,bands=bands).items()}

replay_data = compute_data
