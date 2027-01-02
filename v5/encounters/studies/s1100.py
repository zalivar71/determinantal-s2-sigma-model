from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

eta=np.diag([-1.,1.,1.,1.])
def jets(F,xi):
    g=eta+F.T @ F
    d=m.sqrt(-np.linalg.det(g))
    l=F @ np.linalg.solve(g,xi)
    return d,d*l,d*(xi-F.T @ l)

def seam():
    errs=[]
    jumps=[]
    wrong=[]
    for j in range(1,9):
        F=.22*np.sin(j+np.arange(8).reshape((2,4))*1.89)
        M=np.eye(2)+F @ eta @ F.T
        inv=np.linalg.inv(eta+F.T @ F)
        t=np.array([1.,0.,0.,0.])
        n=np.array([0.,1.,0.,0.])
        A,B,C=t @ inv @ t,n @ inv @ t,n @ inv @ n
        speed=(B-m.sqrt(B*B-A*C))/A
        for char,xi in [(False,t),(False,n),(True,n-speed*t)]:
            d,L,P=jets(F,xi)
            l=L/d
            c=xi @ inv @ xi
            for z in [np.array([.1,.23]),np.array([-.31,.13])]+(
                       [-2*l/(l @ l)] if char else []):
                q=1+l @ z
                e,H,Q=jets(F+np.outer(z,xi),xi)
                errs.extend([abs((e/d)**2-q*q-c*z @ np.linalg.solve(M,z)),
                             np.linalg.norm(H-d*d*(q*l+c*np.linalg.solve(M,z))/e)])
                if char and q>0:
                    errs.extend([np.linalg.norm(H-L),np.linalg.norm(P-Q)])
                elif char:
                    errs.append(np.linalg.norm(H+L))
                    wrong.append(np.linalg.norm(H-L))
                else:
                    jumps.append(np.linalg.norm(H-L))
    return [max(errs),min(jumps),min(wrong)]

def rotor():
    a=.6
    b=m.sqrt(1-a*a)
    axis=np.array([.21,-.51,.7])
    err=[]
    S=[]
    for t in range(17):
        E=np.array([m.cos(a*t),m.sin(a*t),0.])
        V=np.cross(axis,E)
        K=np.cross([0,0,1.],E)
        p0=(a*K-V)/b
        M=np.eye(3)+np.outer(p0,p0)-np.outer(V,V)
        d=m.sqrt(np.linalg.det(M))
        Pi=d*np.linalg.solve(M,V)
        S.append(-p0 @ Pi)
        err.extend([abs(d-(1-a*axis[2])/b),
                    abs(S[-1]-(V @ V-a*axis[2])/(1-a*axis[2]))])
    for k in [-.5,.4,3.2]:
        omega=a-b*k
        d=m.sqrt(1+k*k-omega**2)
        w=(1+k*k-a*omega)/d-b
        err.extend([abs(w-k*k/d),abs((-omega*k+a*k)/d-b*w),
                    abs((-b*omega-k)/d+a)])
    k=-2*b/a
    d=m.sqrt(1+k*k-(a-b*k)**2)
    return [max(err),max(S)-min(S),abs((-b*(a-b*k)-k)/d+a),
            abs(1+(-b/a)**2-(a+b*b/a)**2)]

def wedge():
    errs=[]
    slopes=[]
    for left,right in [(.2,.8),(-.7,.3),(.55,0.),(.91,-.8)]:
        L,R=m.sqrt(1-left*left),m.sqrt(1-right*right)
        k=(right-left)/(L+R)
        omega=(left*R+right*L)/(L+R)
        d=m.sqrt(1+k*k-omega*omega)
        slopes.append(abs(k))
        for speed,a,b in [(-L,left,L),(R,right,R)]:
            xi=np.array([-speed,1.,0.,0.])
            def jet(v,h):
                return jets(np.array([[v,h,0.,0.],[0.]*4]),xi)
            _,l,P=jet(a,0.)
            _,h,Q=jet(omega,k)
            errs.extend([abs(omega+k*speed-a),np.linalg.norm(l-h),
                         np.linalg.norm(P-Q),abs(d-(1+L*R-left*right)/(L+R))])
        for sig in [-1.6,-.93,-.33,0.,.45,.89,1.3]:
            def pair(x):
                return x*np.array([L,left] if x<0 else [R,right])
            x,theta=(pair(sig+1)+pair(sig-1)*[1.,-1.])/2
            expect=left if x<-L else right if x>R else omega+k*x
            errs.append(abs(theta-expect))
    return [max(errs),min(slopes)]

def axes():
    e=np.array([1.,0.,0.])
    B=np.array([0.,.4,-.23])
    def curve(t,i):
        axis=B+i*e
        k=np.linalg.norm(axis)
        return e*m.cos(t*k)+np.cross(axis,e)*m.sin(t*k)/k+axis*i*2*(m.sin(t*k/2)/k)**2
    h=1e-4
    def derivatives(i):
        z=h if i>0 else -h
        x,y,w=[curve(j*z,i) for j in (1,2,3)]
        return (-3*e+4*x-y)/(2*z),(2*e-5*x+4*y-w)/z**2
    a,b=derivatives(-.3)
    c,d=derivatives(.75)
    return [np.linalg.norm(c-a),np.linalg.norm(d-b-1.05*B),np.linalg.norm(d-b)]

def compute_data():
    data=dict(seam=seam(),rotor=rotor(),wedge=wedge(),axes=axes())
    return {k:[round(float(y),10) for y in x] for k,x in data.items()}

replay_data = compute_data
