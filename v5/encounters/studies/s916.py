from pathlib import Path
from math import sqrt, pi, sin, cos, hypot
import json

p = Path(__file__).resolve().parents[1]


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False)+'\n'


def sample_energy():
    # One spatial direction. Input values and first derivatives.
    h,ht,hx = 2.,-.3,.4
    l,lt,lx = .9,.3,-.25
    v,vt,vx = .1,.12,-.15
    V = .7
    u,z,zz,m,mx = .8,-.4,.65,-.3,.25
    ut = v*z+m/h
    zt = vx*z+v*zz+mx/h-m*hx/h**2
    mt = lx*z+l*zz+vx*m+v*mx+V*u
    E = (m*m/h+l*z*z+u*u)/2
    Et = m*mt/h-m*m*ht/(2*h*h)+lt*z*z/2+l*z*zt+u*ut
    Ex = m*mx/h-m*m*hx/(2*h*h)+lx*z*z/2+l*z*zz+u*z
    flux = v*E+m/h*l*z
    div = vx*E+v*Ex+(mx/h-m*hx/h**2)*l*z+(m/h)*(lx*z+l*zz)
    return [Et-div,E,flux-E,flux+E]


def compute_data():
    rows = []
    x,p1,y,p2 = .3,-.2,.4,.7
    for b in (1.,.8,-.8,0.):
        c = sqrt(1-b*b)
        a,d = x+c*y,b*y
        r,s = p1+c*p2,b*p2
        rows.append(a*s-d*r)
    dx,dp,dy,dq = .03,.02,-.01,.04
    full = x*p2-y*p1
    pair = (x-dx)*(p2-dq)-(y-dy)*(p1-dp)
    error = hypot(dx,dp)*hypot(y,p2)+hypot(x,p1)*hypot(dy,dq)+hypot(dx,dp)*hypot(dy,dq)
    L=2*pi
    S=.1
    margins = []
    for beta in (1.,-1.):
        leading = beta*L*S**3/6
        bound = L*(1+2*L)*S**4/24
        margins.extend((leading-bound,leading+bound))
    # R=N_ss at s=0 in the ambient frame (n,e,f), for e perpendicular to f.
    edge = []
    for r in (0.,.75,L):
        x,z = -cos(r)-r*sin(r),-sin(r)+r*cos(r)
        edge.extend([x,z,-r*cos(r),-r*sin(r)])
    # Integrate the two scalar derivative recurrences at the edge,
    # exactly for constants and the first sine and cosine.
    nodes = [(j+.5)*L/4 for j in range(4)]
    v1 = -sum(sin(r) for r in nodes)*L/4
    v2 = -sum(cos(r)-1 for r in nodes)*L/4
    return dict(projections=rows, contamination=[full,pair,error],
                energy=sample_energy(),margins=margins,edge=edge,
                parallel=[v1,v2,v2-v2/2])

replay_data = compute_data
