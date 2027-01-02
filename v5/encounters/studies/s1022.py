import json
from math import sin, cos, exp, sqrt, pi, atan2, hypot, fsum
from pathlib import Path

p = Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data, sort_keys=True, allow_nan=False, indent=2)+'\n'

def add(*vs):
    return tuple(map(fsum,zip(*vs)))

def mul(a,x):
    return tuple(a*t for t in x)

def dot(x,y):
    return fsum(a*b for a,b in zip(x,y))

def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))

def norm(x):
    return sqrt(dot(x,x))

E = ((1,0,0),(0,1,0),(0,0,1))
n,_,e = E

def inv(L):
    cof = [cross(L[i-2],L[i-1]) for i in range(3)]
    det = dot(cof[0],L[0])
    return [mul(1/det,c) for c in cof]  # symmetric

def jet(x,m):
    X,Y,Z = x
    r = hypot(X,Y)
    phi = atan2(Y,X)
    q = 1-(r-2)**2-Z**2
    f = .45*exp(1-1/q)
    d = (0,cos(m*phi),sin(m*phi))
    N = add(mul(cos(f),n),mul(sin(f),d))
    df = mul(-2*f/q**2,add(mul(-sin(f),n),mul(cos(f),d)))
    az = mul(m/r,cross(n,N))
    dr = mul(r-2,df)
    return N,[add(mul(X/r,dr),mul(-Y/r,az)),add(mul(Y/r,dr),mul(X/r,az)),mul(Z,df)]

def accel(x,m,a,h):
    N,G = jet(x,m)
    V = mul(a,cross(e,N))
    A = inv([[float(i==j)+dot(G[i],G[j]) for j in range(3)] for i in range(3)])
    c = [dot(v,V) for v in G]
    s = [dot(row,c) for row in A]
    ell = 1-dot(V,V)+dot(s,c)
    acc = mul(-a*a,cross(e,cross(e,N)))
    for i in range(3):
        acc = add(acc,mul(2*a*s[i],cross(e,G[i])))
        gp = jet(add(x,mul(h,E[i])),m)[1]
        gm = jet(add(x,mul(-h,E[i])),m)[1]
        for j in range(3):
            Hij = mul(.5/h,add(gp[j],mul(-1,gm[j])))
            acc = add(acc,mul(ell*A[i][j]-s[i]*s[j],Hij))
    return add(acc,mul(-dot(N,acc),N))

def torus(m,a,h):
    cols = [[] for _ in range(9)]
    defect = []
    for r,z in ((1.58,.18),(2.2,-.48),(2.65,.23)):
        for k in range(16):
            phi = 2*pi*k/16
            def pos(t):
                return (r*cos(t),r*sin(t),z)
            x = pos(phi)
            N,G = jet(x,m)
            rot = [add(*(mul(-y,v) for y,v in zip(cross(axis,x),G))) for axis in E]
            B = [mul(-1,v) for v in G]+rot+[cross(axis,N) for axis in E]
            for col,v in zip(cols,B):
                col.extend(v)
            dw = mul(.5/h,add(accel(pos(phi+h),m,a,h),mul(-1,accel(pos(phi-h),m,a,h))))
            defect.extend(add(mul(m,cross(n,accel(x,m,a,h))),mul(-1,dw)))
    zero = norm(add(cols[5],mul(m,cols[6])))
    basis = []
    pivots = []
    for i,col in enumerate(cols+[defect]):
        if i==6:
            continue
        for v in basis:
            col = add(col,mul(-dot(v,col),v))
        pivots.append(norm(col))
        if i<9:
            basis.append(mul(1/pivots[-1],col))
    return [m,a,h,zero,min(pivots[:-1]),pivots[-1]]

def ellipsoid(count):
    Ls = (1,1.4,2.4)
    a,lam = .48,.29
    omega = (.05,.05,0)
    P = J = Q = (0.,0.,0.)
    gaps = [0.]*4
    minimum = 1.
    reflection = 0.
    for i in range(count):
        r = (i+.5)/count
        w = 4*pi*Ls[0]*Ls[1]*Ls[2]*r*r/(count*count*16)
        theta = .21*exp(1-1/(1-r*r))
        sn,cs = sin(theta),cos(theta)
        for j in range(count):
            z = (2*j+1)/count-1
            rxy = sqrt(1-z*z)
            for k in range(16):
                phi = 2*pi*k/16
                x = tuple(r*l*v for l,v in zip(Ls,(rxy*cos(phi),rxy*sin(phi),z)))
                g = tuple(-2*theta*y/(l*(1-r*r))**2 for l,y in zip(Ls,x))
                D = cross(x,g)
                u,L = a-dot(omega,D),1+dot(g,g)
                delta = L*(1-(lam*sn)**2)-u*u
                minimum = min(minimum,delta)
                pt,pz = u/sqrt(delta),lam*L*sn/sqrt(delta)
                P = add(P,mul(-w*pt,g))
                J = add(J,mul(-w*pt,D))
                Q = add(Q,mul(w,(sn*pz,-cs*pz,pt-a/sqrt(1-a*a))))
                def H(t):
                    return sqrt(L*(1+pt**2)+(pz+t)**2)
                reflection += w*abs(H(-2*pz)-H(0))
                for l,t in enumerate((-.02,-.01,.01,.02)):
                    gaps[l] += w*(H(t*sn)-H(0)-t*lam*sn**2)
    return [count,minimum,norm(P),*J,*Q,reflection,*gaps]

def compute_data():
    return dict(torus=[torus(m,a,h) for m in (2,-3) for a in (0.,.48) for h in (.0004,.0002)],
                ellipsoid=[ellipsoid(c) for c in (12,24)])

replay_data = compute_data
