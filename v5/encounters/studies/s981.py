from pathlib import Path
import math as m
import itertools as it
import json
import numpy as np

p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'


def need(test,key):
    if not test:
        raise ValueError(key)


def group(n,weights,signs,contacts):
    def states(size):
        return it.product([1,-1],repeat=size)
    def height(s):
        return -sum(w for (i,j),w in weights.items() if s[i]!=s[j])
    exact=sorted({height(s) for s in states(n)
                  if all(s[i]*s[j]==signs[i]*signs[j] for i,j in contacts)})
    labels=list(range(n))
    for i,j in contacts:
        a,b=labels[i],labels[j]
        labels=[a if c==b else c for c in labels]
    roots=sorted(set(labels))
    idx=[roots.index(c) for c in labels]
    size=len(roots)
    mixed=[[0]*size for _ in roots]
    for (i,j),w in weights.items():
        a,b=idx[i],idx[j]
        if a!=b:
            mixed[a][b]+=w*signs[i]*signs[j]
            mixed[b][a]+=w*signs[i]*signs[j]
    # Generate with the condensed matrix only, starting from the reference.
    pred=sorted({height(signs)-sum(mixed[i][j] for i,j in it.combinations(range(size),2)
                                   if flips[i]!=flips[j]) for flips in states(size)})
    rows=list(map(sum,mixed))
    g=m.gcd(*rows,*(2*c for row in mixed for c in row))
    need(pred==exact,'sets')
    need(g==m.gcd(*(a-exact[0] for a in exact)),'gcd')
    need((len(exact)==1)==(not any(map(any,mixed))),'singleton')
    need((len({t%2 for t in exact})==1)==all(r%2==0 for r in rows),'parity')
    return exact,g


def links(orient):
    n=72
    u=np.arange(n)*2*m.pi/n
    b=np.array([1+.5*np.cos(u),0*u,.5*np.sin(u)]).T
    db=orient*np.array([-.5*np.sin(u),0*u,.5*np.cos(u)]).T
    val=0.
    for v in u:
        a=np.array([m.cos(v),m.sin(v),0])
        da=np.array([-m.sin(v),m.cos(v),0])
        val+=np.sum(np.sum(np.cross(da,db)*(a-b),axis=1)/np.linalg.norm(a-b,axis=1)**3)
    return float(val*m.pi/n**2)


def divergence():
    errors=[]
    for z,a,b,g,h,k,c in [(.21,.17,-.31,.27,-.11,.41,1.3),
                           (-.29,-.06,.43,-.4,.28,.21,.53),(.1,.45,0.,.05,.03,-.01,2.)]:
        J=np.array([z,a,b])
        def flux(j):
            th,t,x=j
            D=1+x*x-t*t
            V=np.sqrt(1+c*c*np.cos(th)**2)
            return V*np.array([t,-x])/np.sqrt(D)
        dt=np.array([a,g,h])
        dx=np.array([b,h,k])
        dz=1.e-19
        D=1+b*b-a*a
        V=m.sqrt(1+c*c*m.cos(z)**2)
        dV=-c*c*m.sin(z)*m.cos(z)/V
        div=(flux(J+1j*dz*dt)[0]+flux(J+1j*dz*dx)[1]).imag/dz
        scaled=(div+dV*m.sqrt(D))*D**1.5/V
        formula=g-k+b*b*g-2*a*b*h+a*a*k+D*dV/V
        errors.append(float(abs(scaled-formula)))
    return errors


def contrast(s,sign):
    # Leading characteristic derivatives. Recover G through the full tensor.
    mag=m.exp(-1/s)/s**2
    a,b=mag*(1+sign)/2,mag*(1-sign)/2
    eta=np.diag([-1.,1.,1.,1.])
    basis=np.array([[a,b,0.,0.],[0.,0.,.7*m.cos(m.exp(-1/s)),0.]])
    gram=basis.T @ basis
    g=eta+gram
    T=eta-m.sqrt(-np.linalg.det(g))*np.linalg.inv(g)
    B=eta-T
    reconstructed=m.sqrt(-np.linalg.det(B))*np.linalg.inv(B)-eta
    return float((reconstructed[0,0]-reconstructed[1,1])/mag**2)


def compute_data():
    w={(0,2):1,(1,2):1}
    plus=(1,1,1)
    minus=(1,-1,1)
    d=dict(before=group(3,w,plus,[])[0],
           same=group(3,w,plus,[(0,1)])[0],opposite=group(3,w,minus,[(0,1)])[0])
    edges={(0,i):2**(i-1) for i in range(1,7)}
    star=[group(7,edges,(1,)*7,list(edges)[:k]) for k in range(7)]
    d.update(counts=[len(x) for x,g in star],divisors=[g for x,g in star])
    weights={(0,1):3,(0,2):-7,(0,3):2,(1,2):4,(1,3):1,(2,3):-1}
    extra=[group(4,weights,s,[(0,2),(1,3)][:r])
           for r in range(3) for s in it.product([1,-1],repeat=4)]
    d['signed']=[len(extra),sum(len(x) for x,g in extra),sum(g for x,g in extra)]
    d['link']=[links(1),links(-1)]
    d['divergence']=divergence()
    d['tensor']=[contrast(s,sig) for s in [.15,.10,.08] for sig in [1,-1]]
    d['log_scale']=[(-2/s-4*m.log(s))/m.log(10) for s in [.1,.05,.01,.001]]
    return d

replay_data = compute_data
