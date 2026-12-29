import json
from pathlib import Path
import numpy as np

P = Path(__file__).resolve().parents[1]
pi = np.pi


def constants(n):
    ell = np.sqrt(n**3*np.sin(pi/n)/pi)
    nh = 4*pi*ell**2/n * (pi*(1-1/n))/np.sin(pi/n)
    B = pi*(2*ell**2/n)**2
    return ell, nh, B


def split(z):
    return [float(z.real), float(z.imag)]


def radial(grid, end, T, sign, regular=False):
    n = 4
    ell, nh, B = constants(n)
    xi = sign*B/(2*nh)
    edges = np.arange(-12*grid,end*grid+1)/grid
    x = .5*(edges[1:]+edges[:-1])

    def data(x):
        r = ell*np.exp(x)
        s = 1/np.cosh(n*x)
        q = 1/(1+(n*s/r)**2)
        return r, s*np.exp((n-2)*x), q, 1+q*s*s

    r,h,q,W = data(x)
    re,he,qe,_ = data(edges)
    flux = qe*he**2
    drift = re**2*flux/n
    drift[[0,-1]] = 0.
    m = (r*h)**2/grid
    source = m*W*np.maximum(1-4*x*x,0.)**4
    rate = xi*(1 if regular else np.log(T))
    diag = m*(W-2j*rate)/(T*T)+1j*np.diff(drift)/T
    rhs = source.astype(complex)/(T*T)
    links = flux[1:-1]*grid
    # Eliminate without subtracting nearly equal fluxes, as in 676.
    for i in range(len(x)-1,0,-1):
        a = links[i-1]/(links[i-1]+diag[i])
        diag[i-1] += a*diag[i]
        rhs[i-1] += a*rhs[i]
    z = np.empty_like(diag)
    z[0] = rhs[0]/diag[0]
    for i in range(1,len(x)):
        z[i] = (rhs[i]+links[i-1]*z[i-1])/(diag[i]+links[i-1])
    val = np.log(T)*B*(source @ z)/(2*pi*source.sum()**2)
    return dict(grid=grid,end=end,T=T,sign=sign,regular=regular,value=split(val),
                c=2*nh/B, norm_ratio=2*pi*m.sum()/nh)


def bump(x):
    mask = abs(x)<1.
    out = np.zeros_like(x)
    out[mask] = np.exp(1-1/(1-x[mask]**2))
    return out


def pair(nx,na,ns):
    n,j,k = 8,6,1.
    beta = -(n-1)/n
    ell,nh,_ = constants(n)
    Eps,R = 1/16,64.
    x = ((np.arange(nx)+.5)/nx-.5)*.4
    a = 2*pi*np.arange(na)/na
    svec = ((np.arange(ns)+.5)/ns-.5)*2
    f = bump(svec)
    f /= f.sum()*2/ns
    r = ell*np.exp(x)
    S = 1/np.cosh(n*x)
    h = S*np.exp(j*x)
    mu = 2*pi*r**2*.4/nx
    bands = []
    for side in (-1,1):
        b = bump((x-side*.1)/.06)
        bands.append(b*nh/(mu@(h*b)))
    common = bump(x/.19)
    expected = (mu@(common*n*S/r))/2
    w = mu[:,None]/na*2/ns
    rr = r[:,None]
    S = S[:,None]
    c = np.tanh(n*x)[:,None]
    ca,sa = np.cos(a),np.sin(a)
    J = 1+rr*ca/R
    total = np.zeros(9)
    height = np.zeros(2,dtype=complex)
    dmax = 0.
    px = 0.
    local = 0.
    for s,fs in zip(svec,f):
        er = np.array([np.cos(s/R),np.sin(s/R),0])
        et = np.array([-np.sin(s/R),np.cos(s/R),0])
        ez = np.array([0.,0.,1.])
        pos = (R*J)[...,None]*er + (rr*sa)[...,None]*ez
        l = k*s-n*a
        el = np.stack([-np.sin(l),np.cos(l),np.zeros(na)],axis=-1)
        eth = np.stack([c*np.cos(l),c*np.sin(l),-S*np.ones(na)],axis=-1)
        N = np.cross(eth,el)
        gx = (n*S/rr)[...,None]*(-ca[:,None]*eth+sa[:,None]*el)
        gy = (n*S/rr)[...,None]*(-sa[:,None]*eth-ca[:,None]*el)
        gs = (k*S/J)[...,None]*el
        G = np.stack([gx,gy,gs],axis=-1)
        C = np.eye(3)+G @ G.swapaxes(-1,-2)
        det = np.linalg.det(C)
        base = -gs
        rows = []
        phase = j*a+beta*s+.31
        for i,eta in enumerate((1,-1)):
            amp = fs*(bands[0]+eta*bands[1])[:,None]*np.cos(phase)
            delta = amp[...,None]*eth - (fs*common[:,None]*sa)[...,None]*el
            P = base + Eps*delta
            work = np.sqrt(det+np.einsum('...i,...ij,...j->...',P,C,P))-1
            mom = -np.einsum('...i,...ij->...j',P,G)
            vec = mom[...,0,None]*er+mom[...,1,None]*ez+mom[...,2,None]*et
            rows.append((work,np.concatenate([vec,np.cross(pos,vec),np.cross(N,P)],axis=-1)))
            comp = np.sum((P-base)*(eth+1j*el),axis=-1)/Eps
            height[i] += np.sum(w*h[:,None]*comp*np.exp(-1j*(phase-.31)))/(2*nh)
            if i==0:
                px -= np.sum(w*np.sum(delta*gx,axis=-1))
        dmax = max(dmax,np.max(abs(rows[0][0]-rows[1][0])))
        diff = rows[0][1]-rows[1][1]
        local = max(local,np.max(abs(diff[...,:3])))
        total += np.sum((w*J)[...,None]*diff,axis=(0,1))
    return dict(grid=[nx,na,ns],height=list(map(split,height)),totals=total.tolist(),
                local=local,max_work=dmax,px=px,expected=expected,shift=px/(8*pi*n))


def compute():
    return dict(radial=[radial(g,e,T,j,b) for g,e in [(32,24),(64,24),(64,28)]
                        for T in (10**4,10**8,10**12)
                        for j,b in [(0,False),(1,False),(-1,False),(1,True)]],
                pairs=[pair(*cfg) for cfg in [(40,32,12),(80,64,24),(40,12,12)]])


def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'
