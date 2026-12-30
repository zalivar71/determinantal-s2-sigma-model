from pathlib import Path
import math as m
import json
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq

p=Path(__file__).resolve().parents[1]
a,b=.6,.8
pi=m.pi

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2,default=float)+'\n'

def sample(n):
    x,w=roots_legendre(n)
    t=np.tan(pi*x/2)
    B2=b*b+a*a/(1+(t/b)**2)
    def alpha(z):
        return pi/2*(w @ (1/np.sqrt(1-z*z*B2)-1))
    z=[brentq(lambda z:alpha(z)-y,0,1,xtol=1.e-14) for y in (pi/4,3*pi/4)]
    d=[m.acosh(1/(b*y)) for y in z]
    gap=d[0]-d[1]
    ell=-2*m.log(m.tanh(gap/2))
    def turns(s):
        bs,bf=[m.acos(m.tanh(r)) for r in (s,s+gap)]
        return (2*(bs+bf)+ell/m.tan((bs-bf)/2))/(2*pi)
    j=int(turns(.5))+2
    hi=1.
    while turns(hi)<j: hi+=.5
    s=brentq(lambda u:turns(u)-j,.5,hi,xtol=1.e-14)
    u=s+d[0]
    speeds=[s,s+gap]
    v=np.tanh(speeds)
    h=1/np.cosh(speeds)
    psi=2*sum(np.arccos(v))-2*pi*j
    L=2*b/a*((1+v[0])*psi-h[0]*ell)
    G=-(b*L+2*a*psi)/2
    m0=np.exp(4-4/(1-x*x))
    def cell(sign):
        g=m.asin(a)+.1*sign*m0
        return np.array([np.sin(g)-a,np.cos(g)-b,(1-np.cos(g-m.asin(a)))/2]) @ w/2
    mat=np.array([cell(-1),cell(1)]).T
    lengths=np.linalg.solve(mat[[0,2]],[2*psi,G])
    D0,L0,G0=mat @ lengths
    shift=-L0/2+(b/a)*((1+v)*D0/2+np.array([-1,1])*h*ell)
    margin=(1+v[0])*b*m.sin(m.asin(a)-.1)-(1-v[0])*a*m.cos(m.asin(a)-.1)
    change=(d[1]-m.acosh(1/b))*.1
    angles=[]
    for val in (u-change,u,u+change):
        z1=[1/(b*m.cosh(val-r)) for r in speeds]
        angles.append(dict(u=val,z=z1,angle=[alpha(y) for y in z1]))
    return dict(n=n,order=j,u=u,speeds=speeds,v=v.tolist(),ell=ell,psi=psi,G=G,
                length=lengths.tolist(),total=[D0,L0,G0],margin=margin,shift=shift.tolist(),
                angles=angles)

def dot(x,y):
    return np.einsum('ij,ij->i',x,y)-2*x[:,0]*y[:,0]

def projection(w,z,sign,grid,phase):
    # Reconstruct the normals in laboratory axes at each point of the ray.
    v=m.tanh(w)
    h=1/m.cosh(w)
    Y=np.linspace(-32.,32.,64*grid+1)
    th=np.tanh(Y)
    se=1/np.cosh(Y)
    B=np.sqrt(b*b+a*a*se*se)
    # Integrate T from the forward root of the local dispersion relation.
    F=1/np.sqrt(1-z*z*B*B)
    T=(np.r_[0,np.cumsum((F[1:]+F[:-1])/(2*grid))]+v*(Y+32))/h
    rotor=np.exp(1j*(T+phase))
    def vec(x,z):
        return np.column_stack((x.real,x.imag,z))
    N=vec(rotor*(v+1j*h*th),sign*h*se)
    E=vec(rotor*(h-1j*v*th),-sign*v*se)
    F=np.cross(N,E)
    U=np.column_stack((-a*th,0*Y,E))/B[:,None]
    V=np.column_stack((0*Y,-a*sign*se,b*F))/B[:,None]
    # Project old normal axes onto the new ones. Take rotation of the 2x2 overlap.
    sn=dot(V[1:],U[:-1])-dot(U[1:],V[:-1])
    cs=dot(U[1:],U[:-1])+dot(V[1:],V[:-1])
    angle=float(np.sum(np.arctan2(sn,cs)))
    axes=[]
    for j in (0,-1):
        eq=N[j,0]+1j*N[j,1]
        tangent=1j*eq/abs(eq)
        e=np.array([a,0,tangent.real,tangent.imag,0])/b
        axes.append([float(U[j] @ e-2*U[j,0]*e[0]),V[j,-1],U[j,-1]])
    return dict(w=w,z=z,sign=sign,phase=phase,grid=grid,axes=axes,
                angle=angle+sign*pi,one=m.sin(angle)**2)

def compute(grids=(512,1024)):
    samples=[sample(n) for n in (96,160)]
    ref=samples[-1]
    groups=[]
    for i,rec in enumerate(ref['angles']+[dict(u=None,z=[0.,0.])]):
        for grid in grids:
            for phase in ([0.,.77] if i==1 else [0.]):
                pairs=[[projection(w,z,s,grid,phase) for s in (1,-1)]
                       for w,z in zip(ref['speeds'],rec['z'])]
                values=[m.sin(g['angle']+h['angle'])**2 for g in pairs[0] for h in pairs[1]]
                groups.append(dict(i=i,grid=grid,phase=phase,pairs=pairs,values=values))
    return dict(samples=samples,groups=groups)
