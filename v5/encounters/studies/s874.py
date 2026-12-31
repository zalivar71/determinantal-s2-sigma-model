from pathlib import Path
from math import sqrt,sin,cos,pi,fsum
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def polynomial(k,u,v,a,b):
    m=a/b
    M2=m*m+k*k
    def theta(x):
        return (m,2*x/b,m*x*x)
    def rate(x):
        return (1,2*m*x/(b*M2),m*m*x*x/M2)
    def mul(x,y,n):
        return fsum(x[i]*y[j] for i in range(3) for j in range(3) if i+j==n)
    weight=(1,0,-u*v)
    return [mul(theta(u),theta(v),n)+k*k*mul(weight,weight,n)
            -M2*mul(rate(u),rate(v),n) for n in range(5)]


def compute_data():
    a,b=.6,.8
    m=a/b
    crit=sqrt(2-a*a)/b
    u,v=.23,-.14
    def tangent(P,side):
        tau=(1+P*P)/2
        return ((tau+a*P)/b,side*(P*P-1)/2,m*tau+P/b)
    def dot(X,Y):
        return -X[0]*Y[0]+X[1]*Y[1]+X[2]*Y[2]
    A,B=tangent(u,1),tangent(v,-1)
    metric=[dot(A,A),dot(A,B),dot(B,B),A[0]*B[1]-B[0]*A[1]]
    nodes=((-0.41,-.5),(0.,1.),(.41,-.5))
    def wing(sign,side):
        w=S=Q=0.
        for _,value in nodes:
            P=sign*.12*value
            jac=1+a*P
            t=(a+P)/jac
            z=-side*b*P/jac
            d=sqrt(1+z*z-t*t)
            q=t/d
            w+=jac*((1+z*z)/d-a*q-b)
            S-=jac*q*z
            Q+=jac*(q-m)
        return [w,S,Q]
    def trial(k,sign,order,phase):
        M=sqrt(m*m+k*k)
        def term(x,y,P,Q):
            angle=M*(x+y)/2+phase
            return .5*M*cos(angle)*sin(angle)*polynomial(k,P,sign*Q,a,b)[order]
        return fsum(term(x,y,P,Q) for x,P in nodes for y,Q in nodes)
    def effects(sign,phase):
        return [trial(f*crit,sign,n,phase) for f,n in
                [(0,2),(.5,2),(1,2),(1,3),(1.5,2)]]
    return dict(metric=metric,left=wing(1,1),right=wing(-1,-1),
                remove=polynomial(.5,u,0,a,b)+polynomial(.5,0,v,a,b),
                longitudinal=polynomial(0,u,v,a,b),critical=polynomial(crit,u,v,a,b),
                general=polynomial(.5,u,v,a,b),plus=effects(1,pi/4),
                minus=effects(-1,pi/4),phase=effects(1,-pi/4))

replay_data = compute_data
