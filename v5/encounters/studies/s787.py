"""Quadratures for the two successive coefficients, no time stepping of the full map."""
import json
from pathlib import Path
import numpy as np

p=Path(__file__).resolve().parents[1]

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def sample(n,s):
    u,w=np.polynomial.legendre.leggauss(n)
    f=np.exp(-1/(1-u*u))
    f/=np.sqrt(w @ (f*f/2))
    df=-2*u*f/(1-u*u)**2
    g=w*f*f/2
    radius=(1+u)/2
    phi=np.arange(32)*np.pi/16
    x=(radius[:,None]*np.cos(phi)).ravel()
    y=(radius[:,None]*np.sin(phi)).ravel()
    rr=x*x+y*y
    weight=np.repeat(w*radius*np.pi/32,32)
    B=np.exp(-1/(1-rr))
    radial=-2*B/(1-rr)**2
    lap=B*(-4/(1-rr)**2-8*rr/(1-rr)**3+4*rr/(1-rr)**4)
    H=x**3-3*x*y*y
    A=1+s*H
    ax,ay=3*s*(x*x-y*y),-6*s*x*y
    grad=radial*(x*ax+y*ay)
    product_lap=A*lap+2*grad
    # Slow derivatives and the first linear sine coefficient, zero on t=-8.
    b=B[:,None]*f
    bu=B[:,None]*df
    def b1(v):
        return lap[:,None]*(f*(v+16+u)/4)
    h=A[:,None]*b*g.sum()
    hu=A[:,None]*bu*g.sum()
    # Integrate k_v=-g_v (b_u+b1)-Delta(Fb)/4. Integrate F by changing order.
    int_b1=lap[:,None]*(f*(g @ (u[:,None]+16+u[None,:]))/4)
    base=-A[:,None]*(bu*g.sum()+int_b1)
    phases=2*np.pi*np.arange(12)/12
    sin,cos=np.sin(phases),np.cos(phases)
    ss,cc,sc=np.mean(sin*sin),np.mean(cos*cos),np.mean(sin*cos)
    lost=np.max(abs((-2*sc*b*h) @ w))
    def profile(v):
        k=base-product_lap[:,None]*f*(g @ (v-u))/4
        return (2*(-ss*b*(hu-k)+cc*(bu+b1(v))*h)) @ w
    start=profile(8)
    slope=profile(9)-start
    M=weight @ (H*start)
    net=[weight @ (B*B*ax),weight @ (B*B*ay)]
    moment=(w/2) @ (radius**5*np.exp(-2/(1-radius**2)))*2*np.pi
    rows=[]
    for L in (16,20):
        # Integrate the affine coefficients after A over the actual C envelope.
        avg=g.sum()*start+(g @ (2*L+u-8))*slope
        def read(angle):
            j,k=np.cos(2*angle),np.sin(2*angle)
            D=(x*x-y*y)*j+2*x*y*k
            return [-weight @ (avg*4*D*(x*j+y*k)),-weight @ (avg*4*D*(x*k-y*j))]
        hess=-L*weight @ (B*B*(ax*(12*x*x-4*y*y)-8*x*y*ay))
        rows.append(dict(n=n,s=s,L=L,read=read(0),rot=read(np.pi/8),
                         radial=-weight @ (avg*4*x*rr),net=net,phase=lost,
                         middle=M,predict=-4*L*M/8,derivative=hess,
                         direct=-weight @ (profile(2*L)*4*x*(x*x-y*y)),
                         radial_integral=moment))
    return rows

def compute():
    return dict(rows=[r for n in (48,96,144) for s in (-1/16,0,1/16) for r in sample(n,s)])
