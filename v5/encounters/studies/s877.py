from pathlib import Path
from math import hypot,sqrt,cos,acos,exp
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def lin(a,x,b,y):
    return tuple(a*i+b*j for i,j in zip(x,y))


def compute_data():
    f=(.8,0,.6)
    K=(0,.8,0)
    axis=(0,1,0)
    tang=(.6,0,-.8)
    P=lin(.8,tang,.6,axis)
    Q=axis
    def state(P,Q,K):
        Y=lin(-.3/.7,P,.4/.7,Q)
        U=lin(1,lin(.3,P,.4,Q),.1,Y)
        d=sqrt((1+dot(Y,Y))*(1-dot(U,U))+dot(Y,U)**2)
        h=(1+dot(Y,Y))/d
        S=-dot(U,Y)/d
        pi=lin(h,U,S,Y)
        j=dot(K,lin(S/h,pi,-1/h,Y))
        return h,S,dot(K,pi),j
    h,S,q,j=state(P,Q,K)
    h0,S0,q0,j0=state(axis,axis,axis)
    mechanics=[h,S,h-h0,S-S0,q0-q,j-j0]
    Pu=lin(-.5,f,.7,lin(-.6,tang,.8,axis))
    Qu=lin(-dot(P,Q)/2,f,0,f)
    Puv=lin(-.5*(dot(Pu,Q)+dot(P,Qu)),f,-.25*dot(P,Q),P)
    def rate(x,y):
        return -(x[0]*y[1]-x[1]*y[0])/2
    jet=[rate(Q,P),rate(P,Q),2*dot(Pu,Puv),1-dot(P,K),1-dot(Q,K)]
    L=2.
    H=1.5
    D=1.e10
    m=.7
    d=sqrt(2*L*m/D)
    ell=min(L/2,sqrt(d))
    B=8*d/ell+ell*H
    edge=[(exp(L)-1)/4,d*B+2*B*H,d**2+B**2]
    c=.6
    M=.3
    gap=[V/.8-hypot(V,.75*V-M) for V in (.1,.2,.4)]
    g1=.25
    g2=sqrt((2*1.25-hypot(1,g1))**2-1)
    def phase(g):
        return (g/hypot(1,g)-c)*hypot(1,g)
    angle=acos((g1+g2)/1.5)
    control=[hypot(1,g1)+hypot(1,g2)-2.5,g1+g2-1.5,
             1.5*(cos(angle)-1),(phase(g1)+phase(g2)-2*phase(.75))/2]
    return dict(mechanics=mechanics,jet=jet,edge=edge,gap=gap,control=control)

replay_data = compute_data
