from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

I=np.eye(3)
n,u,v=I
def top(A):
    return np.linalg.eigvalsh(A)[-1]

def probes():
    s=[1.5,3.25]
    R=[1.,3.]
    D=[.4,.22]
    err=[]
    out=[]
    for i,r in enumerate(s):
        def K(x,e):
            y=x+r*n
            l=np.linalg.norm(y)
            a=l-r
            chi=.5-D[i]*(a+i*a*a/r)
            deriv=-D[i]*(1+2*i*a/r)
            return chi*e+.5*deriv*(l*e-y*(y @ e)/l)
        matrices=[]
        for e in I:
            step=1e-5
            J=np.column_stack([(K(step*z,e)-K(-step*z,e))/(2*step) for z in I])
            A=(J+J.T)/2/D[i]
            matrices.append(A)
            for x in [n,u,v,(n+u)/m.sqrt(2),(n-2*u+3*v)/m.sqrt(14)]:
                t=x @ n
                err.append(abs(x @ A @ x+e @ (.5*(3*t*t-1)*n+(1+i)*t*(x-t*n))))
            vel=np.array([.23,-.33,.27])
            S=np.array([.11,.58,-.34])
            drift=(K(-step*vel,e)-K(step*vel,e)) @ S/(2*step)
            err.append(abs(drift+S @ J @ vel))
        out.append(np.array(matrices))
    a,b=-out[0][0]/2,-out[1][0]/2
    return out,[max(err),R[1]-R[0]-s[1]+s[0],2*top(a+b),2*top(a-2*b)]

def jets():
    E=[]
    for a in [0.,.44,.85]:
        b=m.sqrt(1-a*a)
        for t in range(1,21):
            G=.25*np.sin(t+np.arange(6).reshape(2,3)*1.23)
            K=np.array([m.cos(t/5),0.])
            V=a*K+.08*np.array([m.sin(t),m.cos(t)])
            M=np.eye(2)+G @ G.T-np.outer(V,V)
            d=m.sqrt(np.linalg.det(M))
            L=d*np.linalg.inv(M)
            Z=V-a*K
            w=d+V @ L @ Z-b
            U=G.T @ L @ G
            F=-G.T @ L @ Z
            z=Z @ L @ Z
            A=np.diag([1.,-.7,-.3])+m.cos(t)*(np.outer(n,v)+np.outer(v,n))
            l=top(A)
            H=l*I-A
            gap=2*w*l-np.sum(A*U)
            q=np.cos(.71*t+np.arange(3))
            B=np.zeros((4,4))
            B[:3,:3]=A
            B[3,:3]=B[:3,3]=-q/2
            E.append([2*w-U.trace()-z,gap-l*z-F @ H @ F/z,
                      2*w*top(B)-np.sum(A*U)-q @ F,
                      abs(gap-l*(2*w-U.trace())-np.sum(H*U))])
    q=.4
    speed=2*q/(1+q*q)
    grad=1e-3
    d=m.sqrt(1+grad**2*(1-q*q))
    w=(d-1)+q*q*grad**2/d
    return list(np.min(E,axis=0)[:3])+[np.max(E,axis=0)[3],
           abs(grad**2/(d*w)-1-m.sqrt(1-speed**2))]

def overlap():
    def total(q):
        E=sum(w for w,x,y in q)
        J=sum(x+y for w,x,y in q)
        C=sum(max(0,min(x,y)) for w,x,y in q)
        return [max(J-E,0),C]
    return total([(1,1,0),(1,0,1)])+total([(1,1,1),(1,.6,.8)])+total([(1,.3,.2)])

def turns(probe):
    delta=.5
    axis=(n+u)/m.sqrt(2)
    phases=[m.cos(2*m.pi*i/11) for i in range(11)]
    def read(s):
        U=np.zeros((3,3))
        for x in phases:
            for y in phases:
                g=delta*x*m.cos(s)*axis+y*m.cos(2*s)*n
                U+=np.outer(g,g)
        U*=4/((1+delta**2)*len(phases)**2)
        D=2*(delta**2*m.cos(s)**2*np.outer(axis,axis)+m.cos(2*s)**2*np.outer(n,n))/(1+delta**2)
        return np.einsum('ijkl,kl->ij',probe,U),abs(U-D).max()
    err=[]
    data=[]
    for i in [1,2]:
        V=[]
        for j in range(21):
            P,h=read(i*m.pi/4+(j-10*i)*.001)
            err.append(h)
            V.append(P)
        data.append(np.mean(V,axis=0))
    x,y=data
    return [max(err),abs(np.cross(x[0],x[1])[2]),-.5*(y[0]+y[1]) @ n,
            np.max(abs(y[:,1:])),min(abs(np.cross(x[i],y[i])[2]) for i in (0,1))]

def compute_data():
    probeset,control=probes()
    data=dict(probes=control,jets=jets(),overlap=overlap(),turns=turns(probeset))
    return {k:[round(float(y),10) for y in x] for k,x in data.items()}

replay_data = compute_data
