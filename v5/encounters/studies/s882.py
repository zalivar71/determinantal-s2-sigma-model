from math import sqrt,sin,cos
from cmath import exp
import json
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def compute_data():
    a=.6
    b=sqrt(1-a*a)
    m=a/b
    k=1.
    M=sqrt(m*m+k*k)
    B=k*k*(4/(b*b*M*M)-2)
    def A(y):
        return m*m*y*y+2*m*y/b
    r,s=.032,-.051
    full=(m*m+A(r))*(m*m+A(s))/(m*m)+k*k*(1-r*s)**2
    sep=M*M*(1+A(r)/M**2)*(1+A(s)/M**2)
    result={'operator':[full-sep,B]}
    pair=[(-.54,1.),(.16,-1.5),(.92,.5)]
    for name,phase in [('first',0.),('second',.49)]:
        E,Z=0.,0j
        for u,w in pair:
            for v,q in pair:
                t=(u+v)/2
                F=cos(M*t+phase)
                Ft=-M*sin(M*t+phase)
                E-=B*w*q*F*Ft/2
                Z-=B*w*q*F*exp(1j*M*t)/2
        result[name]=[E,Z.real,Z.imag,abs(Z)]
    # Directional coefficients from evaluating the quadratic at unit steps.
    def channels(j,x,y):
        c=1+j*.73+1j*(x+j*y)
        return B*M*(c*c).imag/4,abs(B*c*c/4)
    jac=[]
    for j in (1,-1):
        for x,y in [(1,0),(0,1)]:
            jac.append((channels(j,x,y)[0]-channels(j,-x,-y)[0])/2)
    result['match']=[*jac,jac[0]*jac[3]-jac[1]*jac[2],
                     channels(1,0,0)[1]-channels(-1,0,0)[1]]
    for name,j in [('left',1),('right',-1)]:
        I=W=Q=P=du=0.
        for y in (.09,-.09,.04*j,-.04*j):
            dz=1+a*y
            I+=y*y
            W+=b*y*y/dz*dz
            Q+=((a+y)/b-a/b)*dz
            P+=(a+y)*y/dz*dz
            du+=A(y)/M**2
        result[name]=[I,W,Q,P,du-I]
    return result

replay_data = compute_data
