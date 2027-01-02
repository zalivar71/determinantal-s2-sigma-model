from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def diff(f,x,h=1e-4):
    return (f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h)

def measure(mu,K,G):
    b=1/m.hypot(1,mu)
    a=mu*b
    D=np.column_stack([a*K,G])
    g=np.diag([-1,1,1,1])+D.T @ D
    d=m.sqrt(-np.linalg.det(g))
    pi=-d*D @ np.linalg.inv(g)[:,0]
    h=d+pi @ D[:,0]
    q=pi @ K
    return np.array([h-a*q-b,h-1/b,q-mu])

def jets():
    tests=[(0,[[0]*3]*2),(.4,[[.2,.3,-1],[.5,.4,.7]]),
           (m.pi/2,[[.8,0,.2],[0,.5,-.4]]),(0,[[1,.4,.2],[0,0,0]])]
    for f,G in tests:
        K=np.array([m.cos(f),0])
        G=np.array(G,dtype=float)
        mu=.85
        b=1/m.hypot(1,mu)
        a=mu*b
        C=np.eye(2)+G @ G.T
        M=m.sqrt(np.linalg.det(C))
        k=K @ np.linalg.solve(C,K)
        s=1-k
        r=m.sqrt(1+mu**2*s)
        w,e,q=measure(mu,K,G)
        der=diff(lambda u:measure(u,K,G),mu)
        err=max(abs(w/b-(M*r-1)),abs(b*e-(M/r-1)),abs(q/mu-(M*k/r-1)))
        tangent=max(abs(der[0]+q*b**3),abs(der[1]-a*der[2]),
                    abs(der[2]-(M*k/r**3-1)))
        scale=diff(lambda t:m.exp(3*t)*measure(mu,K,G*m.exp(-t))[0],0)
        yield [float(x) for x in (err,tangent,w,scale,
               abs(q/mu-der[2]-(w/b-b*e)*k/r**2))]

def compute_data():
    y,v=np.polynomial.legendre.leggauss(40)
    s=1-y*y
    def totals(mu,k):
        f=np.array([measure(mu,np.array([i,0]),np.array([[0,0,0],[0,0,-k*m.sqrt(1-i*i)]]))
                    for i in y])
        return (v/(k*s)) @ f
    rows=[]
    for mu in (.4,1.,1.8):
        a=mu/m.hypot(1,mu)
        w,e,q=totals(mu,mu)
        d=diff(lambda u:totals(u,mu),mu,.001)
        slope=-2*m.asinh(mu)/mu
        err=max(abs(w-2*a),abs(e),abs(q+2))
        def gap(k):
            l,h=mu*.9,mu*1.1
            return totals(h,k(h))[2]/h-totals(l,k(l))[2]/l
        rows.append([float(i) for i in (mu,err,max(abs(d[1]-slope),abs(d[2]-slope/a),
                     abs(d[0]-2*(1-a*a)**1.5)),gap(lambda u:mu),gap(lambda u:u))])
    residual=[]
    for z in (-1.5,0,.6):
        mu=.7
        a=mu/m.hypot(1,mu)
        def flux(t,z):
            c,r=m.cos(a*t),m.sin(a*t)
            Y,S=m.tanh(mu*z),1/m.cosh(mu*z)
            N=np.array([c*Y,r*Y,S])
            D=np.array([[-a*r*Y,a*c*Y,0],[mu*c*S*S,mu*r*S*S,-mu*S*Y]])
            g=np.diag([-1,1])+D @ D.T
            return N,-m.sqrt(-np.linalg.det(g))*np.linalg.solve(g,D)
        N=flux(.3,z)[0]
        div=diff(lambda t:flux(t,z)[1][0],.3)+diff(lambda u:flux(.3,u)[1][1],z)
        residual.append(float(np.linalg.norm(div-N*(div @ N))))
    slope=[]
    for R in (.35,5.):
        r=(1+y)/2
        f=.05*(1-r*r)**4
        g=-.4*r*(1-r*r)**3/R
        slope.append(float(2*m.pi*R**3*(v @ (r*r*(np.cos(f)**2*np.hypot(1,g)-1)))))
    M=np.array([2.,1.25,1.1])
    S=np.array([.3,.8,.025])
    def U(x):
        return sum(M*np.sqrt(1+x*S)-1)
    h=.002
    m0=2*diff(U,0,h)
    m1=-4*(-U(-2*h)+16*U(-h)-30*U(0)+16*U(h)-U(2*h))/(12*h*h)
    return dict(jet=list(jets()),branch=rows,pde=residual,sign=slope,
                moment=[float(abs(m0-M @ S)),float(abs(m1-M @ (S*S)))])

replay_data = compute_data
