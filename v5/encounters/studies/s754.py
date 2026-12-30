from pathlib import Path
from itertools import product
import json
import bounds
import numpy as np
from numpy import sin,cos,pi,tan
from scipy.optimize import brentq,root

p=Path(__file__).resolve().parents[1]
a,b=.6,.8
alpha,l,q,kappa=.28,.44,.08,.08
m=(pi-alpha/2)/3
d=1.e-5

def encode(z):
    return json.dumps(z,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def groups(t):
    A=np.array([m-l,m,m+l])
    z=np.arccos((sum(sin(A))-sin(m+2*t))/(2*sin(m-t)))
    return A,np.array([m-t-z,m+2*t,m-t+z])

def S(G,r=alpha):
    return -2*sum(np.log(sin((G-r)/2)/sin((G+r)/2)))

def obs(G):
    return np.array([sum(sin(G)),sum(G),S(G)])

def invert(M,theta,delay):
    j=np.arange(4)
    w=tan(alpha/2)
    F=(-1)**3*np.exp(1j*theta)
    A=(-1j)**j-F*1j**j
    B=(j/1j)*A+M*F*1j**j
    D=(-w)**j-np.exp(-delay/2)*w**j
    U=np.array([A.real,A.imag,B.real,B.imag,D])
    poly=np.r_[1.,np.linalg.lstsq(U[:,1:],-U[:,0],rcond=None)[0]]
    R=np.roots(poly[::-1])
    if not (np.isrealobj(R)): raise ValueError("numerical precondition")
    return np.sort(2*np.arctan(-R))

def algebra():
    triples=[]
    for G in groups(q):
        M,t,u=obs(G)
        w=np.angle(np.exp(2j*t))/2
        t0=w+pi*np.ceil((M-w)/pi)
        inv=invert(M,t0,u)
        triples.append(dict(beta=G.tolist(),M=M,theta=t,S=u,W=2*a*M,phase=2*w,
                            lifted=t0,inverse=inv.tolist(),gap=max(abs(inv-G))))
    X=groups(q)[0]
    v=cos(X)
    vec=np.roll(v,-1)-np.roll(v,1)
    eps=1.e-5
    ds=(S(X+eps*vec)-S(X-eps*vec))/(2*eps)
    exact=-2*sin(alpha)*np.prod([v[i]-v[j] for i in range(3) for j in range(i+1,3)])/np.prod(cos(alpha)-v)
    B=np.array([.50,.81,1.14,1.42])
    end=B[-1]+.025
    sol=root(lambda z:obs(np.r_[z,end])-obs(B),B[:3],tol=1.e-12)
    G=np.r_[sol.x,end]
    return dict(triples=triples,derivative=ds,exact=exact,four=[B.tolist(),G.tolist()],
                diff=max(abs(obs(G)-obs(B))),extra=S(G,.39)-S(B,.39))

def meeting(L,variant):
    pair=groups(q)
    if variant=='BA':
        pair=pair[::-1]
    angles=np.r_[alpha,*pair]
    times=np.repeat([0.,0.,float(L)],[1,3,3])
    v=cos(angles)
    h=sin(angles)
    k=1/h
    lam=tan(angles/2)
    c=np.zeros(7)
    signs=np.ones(7)
    if variant=='changed':
        signs[[1,5,6]]=-1
        c[1:]=[.7,-1.,-.3,1.4,-.4,.15]
    subsets=np.array(list(product([0,1],repeat=7)))
    coef=np.zeros(128)
    for i in range(7):
        for j in range(i):
            coef+=2*np.log(abs((lam[i]-lam[j])/(lam[i]+lam[j])))*subsets[:,i]*subsets[:,j]
    phase=1j**(subsets.sum(axis=1)%4)*np.prod(signs**subsets,axis=1)
    rows=[]
    for j,time in enumerate(np.array([-kappa,.5,1+kappa])*L):
        pred=h[0]*sum(S(G) for G in pair[:j])
        main=np.zeros(7,dtype=int)
        main[1:3*j+1]=1
        diff=subsets-main
        base=np.where((diff==0).all(axis=1))[0][0]
        rest=np.any(diff[:,1:]!=0,axis=1)
        log=diff @ (k*((v[0]-v)*(time-times)+pred)+c)+coef-coef[base]
        slope=diff @ k*h[0]
        height=diff @ h
        coeff=phase/phase[base]
        # All neglected terms and their derivatives on |u|<=d
        upper=np.exp(log[rest]+abs(slope[rest])*d)
        E=sum(upper)
        E1=upper @ abs(slope[rest])
        passed=bool(2**.5*E<1-np.exp(-d) and 2**.5*E1<np.exp(-d))
        rec=dict(t=time,pred=pred,E=E,E1=E1,passed=passed)
        if passed:
            # Separate scan in X-v0*T, no predicted displacement or dominant monomial.
            raw=subsets @ (k*((v[0]-v)*(time-times))+c)+coef
            Xcoeff=subsets @ k
            heightfull=subsets @ h
            def indicators(position):
                logs=raw+Xcoeff*position
                terms=phase*np.exp(logs-max(logs))
                Z=sum(terms)
                H=terms @ heightfull
                Z1=terms @ Xcoeff
                H1=terms @ (heightfull*Xcoeff)
                return (Z/Z.conjugate()).real,(2*(H1/Z-H*Z1/Z**2)).imag,(2*H/Z).imag
            scan=np.linspace(-1,4,251)
            hits=[indicators(z) for z in scan]
            def locate(i):
                ix=[u for u in range(len(scan)-1) if hits[u][i]*hits[u+1][i]<=0]
                found=[brentq(lambda z:indicators(z)[i],scan[t],scan[t+1],xtol=2e-14)
                       for t in ix]
                return max(found,key=lambda z:abs(indicators(z)[2]))
            z0=locate(0)
            z1=locate(1)
            rec.update(I=z0,peak=z1,height=indicators(z1)[2],
                       residual=abs(indicators(z0)[0]))
        rows.append(rec)
    out=dict(L=L,variant=variant,rows=rows)
    if all(z['passed'] for z in rows):
        I=np.array([z['I'] for z in rows])
        times=np.array([z['t'] for z in rows])
        x=(I+v[0]*times)*b/a
        u=.36
        gamma=(1-u*u)**(-.5)
        t=times/a
        U=b*v[0]
        Ip=gamma*(x-u*t)-(U-u)/(1-u*U)*gamma*(t-u*x)
        out.update(shifts=(np.diff(I)/h[0]).tolist(),difference=np.diff(I,2)[0],
                   frame=max(abs(Ip*gamma*(1-u*U)*a/b-I)),xx=np.diff(x,2)[0])
    return out

def compute():
    return dict(algebra=algebra(),certificate=bounds.proof(),cases=[meeting(n,'AB') for n in (128,512,2048,8192)]+
                [meeting(8192,s) for s in ('changed','BA')])
