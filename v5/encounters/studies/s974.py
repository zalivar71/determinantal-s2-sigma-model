from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def cross(x,y):
    a,b,c=x
    d,e,f=y
    return [b*f-c*e,c*d-a*f,a*e-b*d]

def scale(x,s):
    return [s*a for a in x]

def plus(x,y):
    return [a+b for a,b in zip(x,y)]

def minus(x,y):
    return plus(x,scale(y,-1))

def quat(x,y):
    return [x[0]*y[0]-dot(x[1:],y[1:])]+plus(cross(x[1:],y[1:]),
                plus(scale(y[1:],x[0]),scale(x[1:],y[0])))

def jets():
    # coefficient list for exp(b J/2) up to order 2 about z=1
    def leg(v):
        return [[1,0,0,0],[0]+scale(v,-.5),[-dot(v,v)/8]+scale(v,.25)]
    a,b=leg([1,0,0]),leg([0,1,0])
    h=[[0]*4 for _ in range(3)]
    for i in range(3):
        for j in range(3-i):
            h[i+j]=plus(h[i+j],quat(b[i],a[j]))
    return scale(h[1][1:],-2)+scale(h[2][1:],-4)

def flux(J,K):
    h=m.sqrt(1+dot(J,J)+sum(dot(x,x)+dot(J,x)**2 for x in K)
             +sum(dot(cross(x,y),cross(x,y)) for i,x in enumerate(K) for y in K[:i]))
    F=[]
    for x in K:
        a=plus(x,scale(J,dot(J,x)))
        for y in K:
            a=plus(a,minus(scale(x,dot(y,y)),scale(y,dot(x,y))))
        F.extend(scale(a,1/h))
    return [h]+F

def secant(a,b,c,d):
    def f(x,y):
        return flux([0]*3,[[x,0,0],[0,y,0]])
    X,Y=f(a,b),f(c,d)
    return (X[1]-Y[1])*(a-c)+(X[5]-Y[5])*(b-d)

def compute_data():
    N=[1,0,0]
    x,y=[0,1,0],[0,0,1]
    M=cross(x,y)
    # derivatives of the area vector at longitude and latitude zero
    mx=cross(scale(N,-1),y)
    my=cross(x,scale(N,-1))
    K=[cross(M,mx),cross(M,my)]
    out=dict(jets=jets(),area=sum(K,[]),flux=flux([0,.5,-.25],K),
             secant=[secant(2,1.5,1,3),secant(2,0,1,0)])
    n=256
    def integral(f):
        return (2/(3*n))*sum((1 if j in (0,n) else 4 if j%2 else 2)*f(-1+2*j/n)
                            for j in range(n+1))
    out['repeat']=[integral(lambda x:-x),integral(lambda x:-(3+2*x*x)/(1+x*x)**1.5)]
    return out

replay_data = compute_data
