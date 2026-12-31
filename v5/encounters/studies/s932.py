from pathlib import Path
import math
import json
import sympy as sp

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def split(speed,P,x,y):
    # Inverse transform of the two rest-frame boundary rays.
    delta=math.sqrt(1-speed**2)
    a=(x+speed*P)/delta
    norm=math.hypot(a,y)
    result=[]
    for sign in (1,-1):
        col=sign*a/norm
        scale=1+speed*col
        result.extend([scale/2,(col+speed)/scale,delta*sign*y/norm/scale])
    return result

def compute_data():
    def zero(f):
        return int(sp.simplify(f)==0)
    X,Y,t,L=sp.symbols('X Y t L',real=True)
    r2=X**2+Y**2
    B=X**2+(r2-1)**2/4
    speed=zero((1+r2)**2-4*Y**2-4*B)
    invariant=zero(sp.diff(B,X)*Y*(1-2/(1+r2))-sp.diff(B,Y)*X)
    theta=L**2
    F=L*(1+t)
    w=3-t-t**2/2
    Z=L*(1-L)
    source=sp.diff(theta,L)*F+sp.diff(Z,L)
    density=theta*w-sp.integrate(source,(t,0,t))
    flux=theta*F+Z
    checks=[zero(sp.diff(rho,t)+sp.diff(j,L)) for rho,j in
            ((density,flux),(w-density,F-flux))]
    # Initial density 1+z. Vertical speed 1/(1+z); base flow (x+t*z,z).
    z,h=sp.symbols('z h',positive=True)
    q=sp.sqrt((1+z)**2+2*h)-1
    back=sp.sqrt((1+q)**2-2*h)-1
    # Differentiate at fixed starting label; compare at the same observed z.
    def velocity(sign):
        initial=sp.sqrt((1+z)**2-sign*2*h)-1
        height=sp.sqrt((1+X)**2+sign*2*h)-1
        pos=sp.Matrix([t*height,height])
        return (pos.diff(t)+pos.diff(h)).subs(X,initial)
    residual=(velocity(1)+velocity(-1))/2-sp.Matrix([z,0])
    test=[zero((1+q)*sp.diff(q,z)-(1+z)),zero(back-z)]+[zero(v) for v in residual]
    lift=math.sqrt(1+2*.05)-1
    fall=math.sqrt(1-2*.05)-1
    fractions=[]
    for eps in (0.,.1,.01):
        lo=1-eps
        mean=1 if eps else 1.4
        hi=2
        f=(mean-lo)/(hi-lo)
        fractions.extend([f,f*hi+(1-f)*lo])
    return dict(oblique=split(.8,-.25,.3,.9),tangent=split(.96,0,0,1),
                flat=split(0,0,0,1),edge=split(1-1e-6,0,0,1),
                balance=checks,turns=fractions,orbit=[invariant,speed],
                pulse=test,separation=[lift,fall])

replay_data = compute_data
