from math import sqrt,hypot
import json
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    c,k=.6,1.3
    r=.83
    g=(.5,-.4,.15)
    l=(.31,.27,-.11)
    q,w=.24,-.41
    A=(1,*(r*x for x in g))
    B=(q/r,*(q*x+w*y for x,y in zip(g,l)))
    tr=sum(t*t for t in A+B)
    det=sum((A[i]*B[j]-A[j]*B[i])**2 for i in range(4) for j in range(i))
    h2=tr+w*w+sum(x*x for x in l)+r*r*sum((g[i]*l[j]-g[j]*l[i])**2
                                            for i in range(3) for j in range(i))
    data={'matrix':[h2,tr+2*sqrt(det)]}
    def test(t):
        return 1+t*t*(sum(x*x for x in g)-(.25+.3*g[1])**2)
    data['probe']=[test(c),test(1.),test(r)]
    z=.22
    p0=-z*k
    h=hypot(1,c*k)*hypot(1,z/c)
    v=(1+1/(c*k)**2)*p0/h
    gamma=1-v*v
    D=sqrt(1+gamma*c*c*k*k)
    b=gamma*c*c*k/D
    a=sqrt(1-b*b/(gamma*c*c))
    t=sqrt(1-b*b/(gamma*r*r))
    f=.32
    data['edge']=[v,a,v*p0+b*k+a,t*sqrt(1+gamma*f*f)-a,
                  sqrt(gamma)*sqrt(t*t-a*a)*f]
    x=c/(1+c)
    g1=k/x
    q2=k/(1-x)
    data['split']=[x*g1,(1-x)*q2,x*hypot(1,c*g1)+(1-x)*hypot(1,q2),
                   hypot(1,2*k)]
    return data

replay_data = compute_data
