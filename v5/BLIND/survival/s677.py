import json
from pathlib import Path
import math
import numpy as np
from numpy.polynomial.legendre import leggauss

p = Path(__file__).resolve().parents[1]
n, k, R, eps = 8, 1., 100., .07
A = 4*math.pi*n
ell0 = math.sqrt(n**3*math.sin(math.pi/n)/math.pi)/k


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False)+'\n'


def coeff(x,ell):
    r = ell*np.exp(x)
    S = 1/np.cosh(n*x)
    c = np.tanh(n*x)
    h = n*S/r
    q = 1/(1+h*h)
    W = 1+q*(k*S)**2
    C = q*q*c-(1-q)*q/n
    b = k*r*np.sqrt(q)*h/n
    return r,S,c,h,q,W,C,b


def corrector(m,scale,first=False):
    ell = ell0*scale
    x = np.arange(-6*m,6*m+1)/m
    z,dz = leggauss(8)
    xi = x[:-1,None]+(z+1)/(2*m)
    r,S,c,h,q,W,C,b = coeff(xi,ell)
    mu = np.pi/m*dz*r*r
    dot = lambda f: float(np.sum(mu*f))
    E = dot(h*h+(k*S)**2)
    M = dot(W*h*h+b*b)
    speed = 2*A/E
    V = speed*k/(2*n)*r*r*h
    src = 2*k*C*V-(2-speed*W)*h
    cells = np.sum(mu*h*src,axis=1)/(2*np.pi)
    left = np.r_[0.,np.cumsum(cells)]
    right = -np.r_[np.cumsum(cells[::-1])[::-1],0.]
    wrong = dot(h*(2*k*C*((speed+.1)*k/(2*n)*r*r*h)-(2-(speed+.1)*W)*h))/E
    sol = dict(grid=m,scale=scale,E=E,M=M,edge=1-speed,
               area=dot(h*h),gap=dot(h*src)/E,wrong=wrong,
               sat=speed*M/4/(dot(h*h)/2))
    r,S,c,h,q,W,C,b = coeff(x,ell)
    v = speed*k/(2*n)*r*r*h
    d = -np.where(x<=0,left,right)/(r*np.sqrt(q)*h)
    def dr(y):
        a = np.gradient(y,1/m,edge_order=2)
        if not first:
            a[2:-2] = m*(y[:-4]-8*y[1:-3]+8*y[3:-1]-y[4:])/12
        return a/r
    Hv = np.sqrt(q)*(dr(v)+(n*c+1)*v/r)
    Htd = -dr(np.sqrt(q)*d)+n*c*np.sqrt(q)*d/r
    err1 = (2*k*C*v-Htd)/W-(2/W-speed)*h
    err2 = Hv-speed*b
    I = abs(x)<=2
    norm = lambda a,u: float(np.sqrt(np.sum((W*a*a+u*u)[I]*r[I]**2)*2*np.pi/m))
    sol.update(Z=norm(v,d),err=norm(err1,err2)/norm((2/W-speed)*h,speed*b))
    # G_beta(Y-beta Z) - i speed beta (Y-beta Z), measured per |beta|
    sol['scaled'] = [norm(err1,err2)**2+t*t*norm((2/W-speed)*v,-speed*d)**2
                     for t in (1/8,1/16)]
    if not first:
        def residual(t):
            u = h-t*v
            fld = b-t*d
            Htu = -dr(np.sqrt(q)*fld)+n*c*np.sqrt(q)*fld/r
            firstrow = ((2*(k*C+t)*u-Htu)/W-speed*t*u)/t
            secondrow = (np.sqrt(q)*(dr(u)+(n*c+1)*u/r)+speed*t*fld)/t
            return norm(firstrow,secondrow)**2
        sol['scaled'] = [residual(t) for t in (1/8,1/16)]
    return sol


def bump(z):
    return np.exp(-1/(1-z*z))


def leg(m,angles):
    z,w = leggauss(m)
    xx = 2*z/n
    r,S,c,h,_,_,_,_ = coeff(xx,ell0)
    angle = 2*np.pi*np.arange(angles)/angles
    da = 2*np.pi/angles
    area = w*2/n*r*r
    b = bump(z)*A/(2*np.pi*np.sum(area*bump(z)*h*h))
    f = bump(z)/(w @ bump(z))
    x = r[:,None]*np.cos(angle)
    y = r[:,None]*np.sin(angle)
    J = 1+x/R
    ex = np.stack([np.cos(-n*angle),np.sin(-n*angle),np.zeros(angles)],axis=-1)
    ez = np.array([0.,0.,1.])
    ea = np.cross(ez,ex)
    N = S[:,None,None]*ex+c[:,None,None]*ez
    K = np.cross(ez,N)
    et = c[:,None,None]*ex-S[:,None,None]*ez
    ca,sa = np.cos(angle)[:,None],np.sin(angle)[:,None]
    X = -h[:,None,None]*(ca*et-sa*ea)
    Y = -h[:,None,None]*(sa*et+ca*ea)
    Z = k*K/J[...,None]
    G = np.stack([X,Y,Z],axis=-1)
    C = np.eye(3)+G @ G.swapaxes(-1,-2)
    det = np.linalg.det(C)
    mu = J*area[:,None]*da
    def integrate(data):
        return np.sum(mu[...,None]*data,axis=(0,1))
    def rotate(v,t):
        a,b,c = v
        return np.array([a*np.cos(t)-b*np.sin(t),a*np.sin(t)+b*np.cos(t),c])
    maxerr = odd = 0.
    records = []
    for pos in (0.,np.pi,np.pi/3,4*np.pi/3):
        data = np.zeros(11)
        # Compare +1 and -1 at the first two sites, +2 and +2 at the others.
        for s,weight,pulse in zip(z,w,f):
            theta = pos+s/R
            er = np.array([np.cos(theta),np.sin(theta),0.])
            es = np.cross(ez,er)
            point = (R+x[...,None])*er+y[...,None]*ez
            def state(sign):
                pi = -Z-eps*sign*pulse*b[:,None,None]*X
                cpi = (C @ pi[...,None])[...,0]
                energy = np.sqrt(det+np.sum(pi*cpi,axis=-1))
                V = cpi/energy[...,None]
                mat = C-V[...,None]*V[...,None,:]
                back = np.sqrt(np.linalg.det(mat))[...,None]*np.linalg.solve(mat,V[...,None])[...,0]
                flow = -(G.swapaxes(-1,-2)@pi[...,None])[...,0]
                physical = flow @ np.stack([er,ez,es])
                return energy-1,physical,np.cross(N,pi),float(np.max(abs(pi-back)))
            plus,minus = (1,-1) if pos<.1 or pos==np.pi else (2,2)
            a1,p1,q1,e1 = state(plus)
            a2,p2,q2,e2 = state(minus)
            maxerr = max(maxerr,e1,e2)
            odd += weight*float(np.sum(mu*abs(a1-a2)))
            dp = integrate(p1-p2)
            dL = integrate(np.cross(point,p1-p2))
            dq = rotate(integrate(q1-q2),k*(R*pos+s))
            data += weight*np.r_[np.sum(mu*(a1-a2)),dp,dL,dq,dp @ er]
        records.append(data.tolist())
    total = np.sum(records,axis=0)
    return dict(m=m,angles=angles,records=records,energy=float(total[0]),
                momentum=total[1:4].tolist(),angular=total[4:7].tolist(),
                internal=total[7:10].tolist(),absolute=odd,restore=maxerr,
                missing=float(np.linalg.norm(records[0][1:4])),
                height=[float(a[-1]/(2*A*eps)) for a in records])


def compute(first=False):
    return dict(n=n,k=k,R=R,eps=eps,ell=ell0,
                radial=[[corrector(m,q,first) for q in [.5,1.,2.]] for m in (64,128)],
                closed=[leg(40,32),leg(64,48)])
