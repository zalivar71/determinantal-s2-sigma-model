from copy import deepcopy
from math import pi, sin, sqrt
from pathlib import Path
import numpy as np
import json

n, k = 12, 1.
A = 4*pi*n
star = sqrt(n**3*sin(pi/n)/(pi*k*k))
mesh = [64,128]
radii = [200,400,800]
ratios = [.85,1.,1.15]
wide = 10000
extra = .01
angles = 16


def require(cond, label):
    if not cond:
        raise ValueError(label)


class Window:
    def __init__(self, m):
        self.t = np.arange(-24*m,24*m+1)[:,None]/m
        self.r = np.exp(self.t/n)
        self.w = 2*pi*self.r**2/(n*m)
        self.w[[0,-1]] *= .5
        u = (self.t+1.25)/.75
        self.a = np.zeros_like(u)
        self.da = self.a.copy()
        q = abs(u)<1
        self.a[q] = np.exp(1-1/(1-u[q]**2))
        self.da[q] = -2*u[q]*self.a[q]/(.75*(1-u[q]**2)**2)
        arg = np.arange(angles)*2*pi/angles
        self.co, self.si = np.cos(arg), np.sin(arg)

    def shape(self, change):
        t = self.t
        a = change*self.a
        self.s = np.cos(a)/np.cosh(t)+np.sin(a)*np.tanh(t)
        self.d = n*(-1/np.cosh(t)+change*self.da)/self.r
        self.hoop = n*self.s/self.r
        self.aa, self.bb = self.d**2, self.hoop**2

    def charge(self, ell):
        b = np.sqrt((ell**2+self.aa)/(ell**2+self.bb))
        return float(np.sum(self.w*ell**2*b*self.s**2*k**2))

    def tune(self):
        l, r = .8*star,1.2*star
        require(self.charge(l)<A<self.charge(r),'ell bracket')
        for _ in range(44):
            e = (l+r)/2
            if self.charge(e)>A:
                r = e
            else:
                l = e
        return (l+r)/2

    def read(self, ell, radius, sign, kick=0., simple=False):
        rho = self.r*ell
        a = self.d/ell
        b = sign*self.hoop/ell
        c, d = 1+a*a,1+b*b
        B = np.sqrt(c*d)
        J = 1+rho*self.co/radius if radius else np.ones_like(rho)
        require(float(J.min())>0,'window')
        Z = k*self.s/J
        u = kick*self.a/J
        v = -B*Z/d
        C = d+Z**2
        h = np.sqrt(c*C+c*u**2+C*v**2)
        def integ(y):
            return float(np.sum(self.w*ell**2*y)/y.shape[1])
        energy = integ(J*(h-1))
        if simple:
            return energy
        V1, V2 = c*u/h,C*v/h
        m11, m12, m22 = c-V1**2,-V1*V2,C-V2**2
        root = np.sqrt(m11*m22-m12**2)
        rec1 = (m22*V1-m12*V2)/root
        rec2 = (m11*V2-m12*V1)/root
        T = Z**2*m11/root + (1-root)
        tau = -Z*v
        f = -a*b*sign
        U, D = B-1-f, h-B-tau
        alt = tau-f-U+(B-tau)*D/h
        err = max(float(np.max(abs(z))) for z in (T-alt,u-rec1,v-rec2))
        q = integ(J*self.s*v)
        bal = integ(T)
        err = max(err,abs(energy+k*q-integ(f)-integ(J*(U+D)+(J-1)*f+J*(1-J)*tau)),
                  abs(bal+k*q+integ(f)-integ((1-J**2)*tau-U+(B-tau)*D/h)))
        sr, sa = -a*u,-b*v
        sx = integ(J*(sr*self.co-sa*self.si))
        sy = integ(J*(sr*self.si+sa*self.co))
        row = dict(ell=ell,E=energy,Q=q,area=integ(f),T=bal,acc=bal/energy,
                   sx=sx,sy=sy,err=err,U=integ(J*U),D=integ(J*D))
        if not radius:
            band = abs(self.t)<=2
            omega = sa[band]/((h[band]-1)*rho[band])
            speed = tau[band]/(h[band]-1)
            den = n*n+k*k*rho[band]**2
            row.update(omega=float(omega[len(omega)//2]),
                       drift=float(np.max(abs(omega-sign*k*n/den))),
                       slide=float(np.max(abs(speed-k*k*rho[band]**2/den))))
        return row

    def split(self, mode, sign):
        def at(value, simple):
            self.shape(value if mode=='shape' else 0.)
            return self.read(self.tune(),wide,1,value if mode=='kick' else 0.,simple)
        lo, hi = 0., .3
        target = 2*A+extra
        require(at(0.,True)<target<at(sign*hi,True),'split bracket')
        for _ in range(40):
            mid = (lo+hi)/2
            if at(sign*mid,True)>target:
                hi = mid
            else:
                lo = mid
        value = sign*(lo+hi)/2
        return dict(at(value,False),mode=mode,lam=value)


def compute():
    data = dict(flat=[],bend=[],split=[])
    for m in mesh:
        obj = Window(m)
        obj.shape(0.)
        for ratio in ratios:
            for sig in (-1,1):
                data['flat'].append(dict(obj.read(star*ratio,0,sig),m=m,ratio=ratio,sig=sig))
            for r in radii:
                row = obj.read(star*ratio,r,1)
                data['bend'].append(dict(row,m=m,R=r,ratio=ratio,
                                         diff=row['acc']-(ratio**2-1)/(ratio**2+1)))
        for mode in ('shape','kick'):
            for sig in (-1,1):
                data['split'].append(dict(obj.split(mode,sig),m=m))
    return data


def audit(data):
    require([len(data[t]) for t in ('flat','bend','split')]==[12,18,8],'inventory')
    err = max(r['err'] for group in data.values() for r in group)
    require(err<1e-8,'tensor')
    for r in data['flat']:
        a = r['ratio']**2
        require(max(abs(r['E']-A*(1+a)),abs(r['Q']+A*a/k),abs(r['area']-A),
                    abs(r['acc']-(a-1)/(a+1)))<1e-8,'normalization')
        require(max(r['drift'],r['slide'],abs(r['omega']-r['sig']*k*n/(n*n+k*k*r['ell']**2)))<1e-8,'flow')
    quot = []
    for m in mesh:
        for j in ratios:
            seq = [r['diff'] for r in data['bend'] if r['ratio']==j and r['m']==m]
            require(min(seq)>0,'curvature')
            quot.extend(a/b for a,b in zip(seq,seq[1:]))
    require(3.9<min(quot)<=max(quot)<4.1,'curvature')
    rows = data['split']
    gap = max(max(abs(r['E']-2*A-extra),abs(k*r['Q']+A),abs(r['sx']),abs(r['sy'])) for r in rows)
    require(gap<1e-8,'budget')
    require(all((1 if r['mode']=='kick' else -1)*r['T']>1e-4 for r in rows),'response')
    step = max(abs(a[x]-b[x]) for a,b in zip(rows[:4],rows[4:]) for x in ('ell','lam','T'))
    require(step<1e-5,'step')
    return dict(tensor=err,low=min(quot),high=max(quot),gap=gap,step=step)


def mutations(data):
    for group,key in [('flat','E'),('flat','omega'),('bend','diff'),('split','Q'),('split','T')]:
        copy = deepcopy(data)
        copy[group][0][key] *= -1
        yield copy
