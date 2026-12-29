from copy import deepcopy
from fractions import Fraction as F
import json
from math import lgamma, log, pi
from pathlib import Path
import numpy as np

n = 96
a = n+2
counts = [8,16,32,64,128]
grids = [512,1024]
steps = [1024,2048]


def require(test, name):
    if not test:
        raise ValueError(name)


def mul(p,q):
    x,y = p
    u,v = q
    return (x*u-y*v,x*v+y*u)


def coefficients(slope,disperse):
    rows = []
    for j in range(4):
        j *= disperse
        q = (F(a*a,a*a+j*j),F(a*j,a*a+j*j))
        p = (F(1),F(0))
        for _ in range(a):
            p = mul(p,q)
        rows.append((p[1],p[0]-1,slope*mul(p,q)[1]))
    return rows


def cert():
    m = F(n+1,a)
    rows = coefficients(1,1)
    u,v,w = rows[1]
    h,k,l = rows[2]
    det = u*k-v*h
    x,y = (v*l-k*w)/det,(h*w-u*l)/det
    ys = [m*(r*x+(s+1)*y+t) for r,s,t in rows]
    b = -ys[0]
    conditions = [ys[0]-ys[1],b+ys[0],2*ys[1]-ys[2]-ys[0],ys[1]-ys[0]]
    w0,l0 = [r[2] for r in coefficients(0,1)[1:3]]
    frozen = [[int(x),int(y)] for x,y,_ in coefficients(1,0)[1:3]]
    return dict(det=str(det),x=str(x),y=str(y),b=str(b),Y=list(map(str,ys)),
                conditions=list(map(str,conditions)),third=str(ys[2]-ys[3]),
                no_slope=[str((v*l0-k*w0)/det),str((h*w0-u*l0)/det)],
                frozen=frozen)


def grid(N):
    lam = np.linspace(0,4,N+1)
    w = np.zeros_like(lam)
    w[1:] = np.exp((n+1)*log(a)-lgamma(n+1)+n*np.log(lam[1:])-a*lam[1:])*4/N
    w[-1] *= .5
    return lam,w


def windows(H,lam,w,z):
    om = np.sqrt(1+lam/H)
    phase = 2*lam/(1+om)
    s = np.exp(1j*phase)
    g = 2j*H*om
    left = (s-1)/g
    right = (left-1)/g
    wave = -2*H*lam*(z+lam)*w
    return np.array([[(wave*s**j*c).sum().real for c in (left,right)] for j in range(3)])


def solve(j,lam,w):
    H = 2*pi*j
    off = windows(H,lam,w,0)
    def f(p):
        d,b,x,y = p
        r = windows(H,lam,w,x+1j*y)
        u,v = r[0]
        return np.array([u+d,b+d/2+v,r[1,0]-u,r[1,1]-v])
    c = f(np.zeros(4))
    mat = np.column_stack([f(e)-c for e in np.eye(4)])
    p = np.linalg.solve(mat,-c)
    d,b,x,y = p
    z = x+1j*y
    val = windows(H,lam,w,z)+[d,d/2]
    third = val[2]
    dd = -(off[0,0]+off[1,0])/2
    bb = -(off[0,0]+dd+off[0,1]+off[1,1]+dd)/2
    q = f([dd,bb,0,0])
    overall = max(abs(2*q[0]+q[2]),abs(2*q[1]+q[0]+q[3]))
    osc = lam/(1+np.sqrt(1+lam/H))
    v0,v1 = np.exp(-1j*osc)-1,np.exp(1j*osc)-1
    gap = np.sum(w*(abs(v0+(z+lam)*v1)**2+(1+lam/H)*abs(-v0+(z+lam)*v1)**2))
    return dict(j=j,H=H,p=p.tolist(),res=float(max(abs(f(p)))),gap=float(gap),
                third=float(third[0]),end=float(overall),miss=float(max(abs(q))),
                win=val.tolist())


def direct(row,N,lam,w):
    H = row['H']
    d,b,x,y = row['p']
    z = x+1j*y
    k2 = lam/H
    om = np.sqrt(1+k2)
    base = np.sum(w*(1+abs(z+lam)**2))
    err = 0.
    weights = np.ones(N+1)
    weights[1:-1:2] = 4
    weights[2:-1:2] = 2
    weights /= 3*N
    for j in range(3):
        data = []
        for i in range(N+1):
            t = (j+i/N)*H
            e = np.exp(1j*om*t)
            u = e.conj()+(z+lam)*e
            ut = 1j*om*(-e.conj()+(z+lam)*e)
            pressure = .5*np.sum(w*(abs(ut)**2+(1-k2)*abs(u)**2))
            data.append(d+H**2*(pressure-base))
        got = [np.sum(weights*data),np.sum(weights*data*(1-np.arange(N+1)/N))]
        err = max(err,float(max(abs(np.array(got)-row['win'][j]))))
    return err


def compute():
    exact = cert()
    x,y,b = [float(F(exact[key])) for key in ('x','y','b')]
    target = np.array([0,b,x,y])
    tracks = []
    for size in grids:
        l,w = grid(size)
        z = x+1j*y
        ys = [float(np.sum(w*l*(z+l)*np.exp(1j*l*j)).imag) for j in range(4)]
        rows = [solve(j,l,w) for j in counts]
        for r in rows:
            r['err'] = float(max(abs(np.array(r['p'])-target)))
        tracks.append(dict(size=size,Y=ys,rows=rows))
    direct_err = [direct(tracks[-1]['rows'][0],N,l,w) for N in steps]
    return dict(cert=exact,tracks=tracks,direct=direct_err)


def audit(data):
    q = data['cert']
    require(abs(F(q['det']))>F(2,5) and q['conditions']==['0']*4 and F(q['b'])!=0,'rank')
    require(q['no_slope']==['0','0'] and q['frozen']==[[0,0],[0,0]],'controls')
    require(q==cert(),'certificate')
    require(F(4264,10**7)<F(q['third'])<F(4265,10**7),'interval')
    y = np.array([float(F(r)) for r in q['Y']])
    p,r = data['tracks']
    e = max(float(max(abs(y-t['Y']))) for t in (p,r))
    require(e<1e-10 and max(abs(np.array(p['Y'])-r['Y']))<1e-10,'moments')
    require([t['size'] for t in (p,r)]==grids and all([t['j'] for t in z['rows']]==counts
            for z in (p,r)),'inventory')
    rows = r['rows']
    delta = max(float(max(abs(np.array(u['p'])-v['p']))) for u,v in zip(p['rows'],rows))
    require(delta<1e-9 and all(t['res']<1e-9 and t['end']<1e-9 and t['miss']>1e-5
            and t['gap']>1e-5 for t in p['rows']+rows),'joint')
    ratio = rows[-2]['err']/rows[-1]['err']
    require(1.8<ratio<2.2,'order')
    require(data['direct'][1]<min(1e-5,data['direct'][0]),'direct')
    third = float(F(q['third']))
    require(abs(third)>0 and rows[-1]['third']*third>0,'third')
    return dict(rank=float(F(q['det'])),step=delta,order=ratio,moments=e,third=third,
                x=float(F(q['x'])),y=float(F(q['y'])),b=float(F(q['b'])))


def mutations(data):
    for j in range(5):
        d = deepcopy(data)
        row = d['tracks'][-1]['rows'][-1]
        if j==0:
            d['cert']['det']='0'
        elif j==1:
            row['miss']=0.
        elif j==2:
            row['err']*=4
        elif j==3:
            d['direct'][1]=1.
        else:
            row['third']*=-1
        yield d
