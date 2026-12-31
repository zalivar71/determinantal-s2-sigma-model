from math import sqrt,sin,cos,hypot
import json
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    V,k,om,Q=1.7,1.2,.7,-.31
    P=(.4,.53,-.17)
    L=hypot(1,k)
    d=sqrt(L*L-om**2)
    q=om/d
    A=(V,V*k,0,0)
    B=(V*q+Q,V*q*k-P[0],-P[1],-P[2])
    tr=sum(t*t for t in A+B)
    det=sum((A[i]*B[j]-A[j]*B[i])**2 for i in range(4) for j in range(i))
    H=sqrt(tr+2*sqrt(det))
    E=H-V*L*L/d
    X=(Q-k*P[0])/L
    Y=sqrt(Q**2+sum(t*t for t in P)-X**2)
    e=(om*X+d*Y)/L
    vol=(Q**2+sum(t*t for t in P)-E*E)*d/(2*L**2*(E-e))
    res={'matrix':[H,E,vol,det]}
    d1=1e-6
    w1=-sqrt(L*L-d1*d1)
    cost=hypot(V*w1/L+X,V*d1/L+Y)-V
    res['shrinking']=[cost,hypot(V-X,Y)-V]
    f=.37
    n,c=sin(f),cos(f)
    G=(.23,-.52,.46)
    S=-q*k
    area=c*c*k*k*(G[1]**2+G[2]**2)
    h=sqrt(1+c*c*k*k+sum(x*x for x in G)+area+q*q/(c*c)+S*S)
    h0=L**2/d
    r=h-(1+k*k*c*c+q*q+S*S)/h0
    res['latitude']=[h*h-h0*h0,2*h*r,k*k-q*q]
    for name,p0 in [('low',.46),('high',2.4)]:
        C=1.1
        u=min(C,V*p0/C)
        res[name]=[sqrt(V*V+C*C+p0*p0+u*u+2*abs(V*p0-C*u))]
    return res

replay_data = compute_data
