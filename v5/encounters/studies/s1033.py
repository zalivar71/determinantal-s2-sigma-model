from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(G,V):
    D=np.column_stack([V,G])
    g=np.diag([-1,1,1,1])+D.T @ D
    d=m.sqrt(-np.linalg.det(g))
    pi=-d*D @ np.linalg.inv(g)[:,0]
    return np.array([d-1+V @ pi,-pi @ G[:,0],V[0]*G[1,0]-V[1]*G[0,0]])

def compute_data():
    lo,hi=m.pi/2,m.pi
    for _ in range(55):
        b=(hi+lo)/2
        if m.tan(b/2)<b:
            lo=b
        else:
            hi=b
    k=b/(1-m.cos(b))
    g=lambda t: t-k*(1-m.cos(t))
    a=(m.pi/2+b)/2
    c=min(-k*m.cos(a)/2,4*g(m.pi/2)/m.pi**2,g(a)/m.pi**2)
    angles=np.linspace(0,m.pi,301)
    rem=angles-k*(1-np.cos(angles))-c*np.minimum(angles,abs(angles-b))**2
    r=(1+m.cos(b))/2
    z=m.acos(r)
    samples=[]
    for u,v in [([b,-b,0,0],[-b,b,0,0]),([b,-b,0,0],[0,0,b,-b]),
                ([b,-b,0,0],[b,-b,0,0]),([z,-z],[z,-z])]:
        u,v=np.array(u),np.array(v)
        A,B=np.mean(np.exp(1j*u)),np.mean(np.exp(1j*v))
        C=np.mean(np.exp(1j*(u+v)))
        gap=np.mean(abs(u)+abs(v))-2*k*(1-r)
        samples.append([float(max(abs(A-r),abs(B-r),abs(C.imag))),float(C.real),
                        float(gap),float(gap-c/8*max(2*r-1-C.real,0)**2)])
    x,w=np.polynomial.legendre.leggauss(80)
    x,w=(x+1)/2,w/2
    R=m.sqrt((1-b/(2*m.pi))**(-2)-1)/2
    phase=np.exp(2j*m.pi*x)
    t=R*(1-phase)
    tx=-2j*m.pi*R*phase
    line=w @ (2*np.imag(np.conj(t)*tx)/(1+abs(t)**2))
    # One rising side, linear ramps, one unit height.
    q=x[:,None]
    factor=2/(1+abs(q*t)**2)
    X,Y=q*tx*factor,t*factor
    J=np.imag(np.conj(X)*Y)
    area=w @ abs(J) @ w
    vel=.6
    gam=1/m.sqrt(1-vel**2)
    costs=[]
    for length in (.2,.04,.008,.0016):
        T=abs(X/length)**2+(J/length**2)**2
        d=np.sqrt(1+abs(Y/length)**2+(1-vel**2)*T)
        P=vel*T/d
        def total(f):
            return length**2*(w @ f @ w)
        E=total(d-1+vel*P)
        Px=total(P)
        costs.append([length,float(E),float(Px),float(m.hypot(Px,area)),float(abs(E-gam*b)+abs(Px-vel*gam*b))])
    G=np.array([[1.1,.3,.2],[-.4,.7,-.9]])
    e,S,F=jet(G,-vel*G[:,0])
    B=np.cross(G[0],G[1])
    T=G[:,0] @ G[:,0]+B[1:] @ B[1:]
    d=m.sqrt(1+np.sum(G[:,1:]**2)+B[0]**2+(1-vel**2)*T)
    G[:,1:]=0
    E0,S0,F0=jet(G,.25*np.array([-G[1,0],G[0,0]]))
    return dict(angle=[b,k,c,float(min(rem))],pairs=samples,
                cap=[float(line),float(area)],cost=costs,
                flux=[float(j) for j in (e,S,F,abs(e-d+1-vel*S)+abs(S-vel*T/d),E0,S0,F0)])

replay_data = compute_data
