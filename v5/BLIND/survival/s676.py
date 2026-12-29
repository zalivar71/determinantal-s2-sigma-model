from pathlib import Path
import math
import json
import numpy as np

P = Path(__file__).resolve().parents[1]
n, k = 4, 1.
ell = math.sqrt(n**3*math.sin(math.pi/n)/math.pi)/k


def weight(x, scale):
    r = ell*scale*np.exp(x)
    s = 1/np.cosh(n*x)
    g = (n*s/r)**2
    p = (k*s)**2
    q = 1/(1+g)
    return r, s, g, p, q


def geometry(grid, scale):
    x = (np.arange(24*grid)+.5)/grid-12
    r,s,g,p,q = weight(x,scale)
    def integ(data):
        return float(2*np.pi*np.sum(r*r*data)/grid)
    area, axial = integ(g),integ(p)
    # Moment from radial norm of the moving direction
    h = n*s/r
    M = integ(h*h*(1+(k*r/n)**2))
    E = area+axial
    out = dict(scale=scale, E=E, A=area, move=M, push=integ(g*(1+q*p)),
               incline=integ(p*q), edge=1-2*integ(h*h)/M,
               stress=integ(p-g)/E, boosts=[])
    a = np.arange(16)*2*np.pi/16
    fx = h[:,None,None]*np.stack([-np.cos(a),np.sin(a)],axis=-1)
    fy = h[:,None,None]*np.stack([-np.sin(a),-np.cos(a)],axis=-1)
    z = np.zeros_like(fx)
    z[:,:,1] = k*s[:,None]
    for v in [-.2,.2]:
        ga = 1/math.sqrt(1-v*v)
        X,Y,Z,V = ga*(fx+v*z),fy,z,-ga*(v*fx+z)
        G = np.stack([X,Y,Z],axis=-1)
        C = np.eye(2)+G @ G.swapaxes(-1,-2)-V[...,None]*V[...,None,:]
        d = np.sqrt(np.linalg.det(C))
        pi = d[...,None]*np.linalg.solve(C,V[...,None])[...,0]
        work = np.sum(pi*V,axis=-1)+d-1
        momentum = -np.sum(pi*X,axis=-1)
        out['boosts'].append(dict(v=v,energy=integ(work.mean(1))/ga,
                                  px=integ(momentum.mean(1))/ga))
    return out


def radial(grid,j,T,xi):
    ends = np.arange(38*grid+1)/grid-14
    x = (ends[1:]+ends[:-1])/2
    r,s,g,p,q = weight(x,1)
    h = s*np.exp(j*x)
    re,se,_,_,qe = weight(ends,1)
    faces = qe*(se*np.exp(j*ends))**2
    # Integrated -2i L_res r^2 h^2, then scale equation by cell width.
    drift = k/n*np.diff(re*re*faces)
    drift[0] += k/n*(re[0]**2*faces[0])
    drift[-1] -= k/n*(re[-1]**2*faces[-1])
    mass = (r*h)**2/grid
    W = 1+q*p
    f = np.maximum(1-4*x*x,0.)**4
    src = mass*W*f
    diag = mass*(W-2j*xi)/(T*T)+1j*drift/T
    rhs = src.astype(complex)/(T*T)
    # Eliminate inward, keeping only the extra diagonal over the left flux.
    links = faces[1:-1]*grid
    for i in range(len(x)-1,0,-1):
        a = links[i-1]/(links[i-1]+diag[i])
        diag[i-1] += a*diag[i]
        rhs[i-1] += a*rhs[i]
    y = np.empty_like(diag)
    y[0] = rhs[0]/diag[0]
    for i in range(1,len(x)):
        y[i] = (rhs[i]+links[i-1]*y[i-1])/(diag[i]+links[i-1])
    val = sum(src*y)
    row = dict(j=j,T=T,xi=xi,value=[float(val.real),float(val.imag)])
    if j<=n-3:
        pred = src.sum()**2/np.sum(mass*(1+(k*r/n)**2-2j*xi))
        row['pred'] = [float(pred.real),float(pred.imag)]
    else:
        row['logvalue'] = float(val.real*math.log(T))
    return row


def compute():
    return dict(n=n,k=k,ell=ell,
                geometry=[[geometry(grid,scale) for scale in [.5,1.,2.]] for grid in [16,32]],
                radial=[[radial(grid,j,T,xi) for j,xi in [(-1,0),(-1,-2),(-1,2),(-4,0),(2,0)]
                         for T in (100,10000,1000000)] for grid in (32,64)])


def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'
