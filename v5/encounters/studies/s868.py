from pathlib import Path
from math import sqrt,sin,cos,pi,fsum
import json
p=Path(__file__).resolve().parents[1]
a,b,n=.96,.28,1
m=a/b
R=n/m
speed=.75


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def sample(rho):
    g=n/rho
    d=sqrt(1+g*g)
    V=a*g/(d*(d-b))
    U=g/(d*m)
    return [V,U,1-d*d*V*V,1-d*d*U*U,d]


def strip():
    h=R*1.e-5
    width=h/2
    T=Z=h
    wmax=1/b-b
    wmin=sample(R+h)[4]-b
    vmin=a*n/(R+h)*b/wmax
    Lmax=(h/(R*wmin))**2
    left=width*T*Z*wmin*vmin**2
    right=(R+h)*wmax*Lmax/vmin**2*(4*width*Z+16*T*Z+16*width*T)
    return [left,right,h,wmin,a*pi/(2*speed)]


def horizontal(rho):
    # Positive half-circle, symmetric about the tangent.
    def midpoint(fun,N):
        return fsum(fun((i+.5)*pi/(2*N)) for i in range(N))/N
    def weight(beta):
        ell=rho*cos(beta)
        return midpoint(lambda y:(1+(sin(y)*ell/n)**2)**(-1.5),48)
    # The first derivative of the angular flux does not match at the endpoints.
    # Integrate at fixed order using midpoint extrapolation in the angular step.
    row=[midpoint(lambda beta:cos(beta)*weight(beta),8*2**i) for i in range(5)]
    for j in range(1,5):
        row=[(4**j*y-x)/(4**j-1) for x,y in zip(row,row[1:])]
    return [pi/(2*speed)*midpoint(weight,48),pi/2*row[0]]


def matrix():
    c,p0,f1,g=.81,.72,.54,.69
    # In the longitude/latitude orthonormal basis, C is diagonal.
    A=1+g*g*c*c
    B=1+f1*f1
    H=sqrt(A*B+A*(p0*c)**2)
    S=-p0*c*c*g
    j=-(g*c)*(B+(p0*c)**2)*c/H
    omega=A*p0/H
    return [H,S,j,omega,S-a*j]


def turn(u):
    lam=.25
    k=.6
    U=(u,sqrt(1-u*u))
    A=[lam-a*k*U[0],-a*k*U[1]]
    B=[1+k*U[0],k*U[1]]
    return [sum(x*y for x,y in zip(A,B)),A[0]+a*B[0],A[1]+a*B[1]]


def compute_data():
    return dict(inner=sample(.98*R),sheet=sample(R),outer=sample(1.02*R),
                strip=strip(),horizontal=horizontal(R+strip()[2]*.75),matrix=matrix(),
                turn=turn(1)+turn(0)+turn(-1))

replay_data = compute_data
