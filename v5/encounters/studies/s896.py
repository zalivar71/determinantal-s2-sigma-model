from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    a,b=F(3,5),F(4,5)
    m=a/b
    h,j=F(1,3),F(-2,7)
    B0=b-a*j
    rigid=[(a*a*h*h+b*B0)-b*(B0*(1-h*h)-a*h*h*j)]
    P,dP=F(2,7),F(-1,4)
    T=m*(1+P*P)+2*P/b
    B=m*P+1/b
    local=[]
    for k2 in [0,1,F(2)-m*m]:
        D=m*T+k2
        M2=m*m+k2
        f,fu,fv=F(2),F(-3),F(5)
        Z=-4*dP*fv*fv+m*m*dP*f*f+B*2*f*(m*fu+T*fv)
        fuv=-D*f/4
        R=Z+4*dP*fv*fv+8*P*fv*fuv-m*m*dP*f*f-2*m*B*f*fu+8*m*fv*fuv/(b*M2)
        local.extend([B*T-P*D-m*D/(b*M2),R])
    vals=[(-F(25,64))**j/factorial(j)**2 for j in range(5)]
    series=[sum(vals[r]*vals[n-r] for r in range(n+1)) for n in range(5)]
    w1,w2,I1,I2=F(3),F(5),F(1,8),F(2,5)
    k2=1
    M2=m*m+k2
    d1,d2=[m*m*i/M2 for i in [I1,I2]]
    order=[-k2*M2*((w1+d1)*d2-(w2+d2)*d1)/(2*a)]
    branch=[]
    for s in [F(5,4),F(4,5)]:
        P=(s-1)/a
        for C in (1,2):
            k2=C/b**2-m**2
            branch.append((m*(m*(1+P*P)+2*P/b)+k2)/(s*(m*m+k2)))
        branch.append(P*P/s)
    v=F(7,25)*b
    d=b*F(24,25)
    cost=[b*b/d-b,d*d+v*v]
    return {key:[str(z) for z in g] for key,g in dict(rigid=rigid,local=local,series=series,
        order=order,branch=branch,cost=cost).items()}

replay_data = compute_data
