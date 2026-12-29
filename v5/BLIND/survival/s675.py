from copy import deepcopy
from math import pi, sqrt, sin, factorial
from pathlib import Path
import json
import numpy as np

folder = Path(__file__).resolve().parents[1]
n,k = 5,1.
ell = sqrt(n**3*sin(pi/n)/pi)/k
A = 4*pi*n
grids = [(80,32,8),(112,48,16)]
js = list(range(n-1))+list(range(-2,-n-1,-1))


def require(ok,name):
    if not ok:
        raise ValueError(name)


class System:
    def __init__(self,N,M):
        r,w = np.polynomial.legendre.leggauss(N)
        u = (1+r)*.5
        R = u/(1-u)
        self.z = (R[:,None]*np.exp(2j*pi*np.arange(M)/M)).ravel()
        self.w = np.repeat(pi/M*w*R/(1-u)**2,M)
        self.pows = self.z[None,:]**np.arange(n+1)[:,None]
        self.X = 1j*(self.z+self.z.conj())

    def forms(self,a):
        P = a[:n-1]@self.pows[:n-1]
        Q = self.pows[n]+a[n-1:]@self.pows[n-2::-1]
        S = abs(P)**2+abs(Q)**2
        B = np.vstack([self.pows[:n-1]*Q,-self.pows[n-2::-1]*P])/S
        D = (abs(Q)**2-abs(P)**2)/S
        H = 4*self.w*D
        rhs = (B.conj()@((P*Q/S)*self.X*H))
        return (B.conj()*H)@B.T,rhs,P,Q,S

    def velocity(self,a):
        mass,rhs,*_ = self.forms(a)
        return np.linalg.solve(mass,rhs)

    def advance(self,a,h):
        f = self.velocity
        k1 = f(a)
        k2 = f(a+h*k1/2)
        k3 = f(a+h*k2/2)
        k4 = f(a+h*k3)
        return a+h*(k1+2*k2+2*k3+k4)/6

    def snapshot(self,a,t):
        mass,rhs,P,Q,S = self.forms(a)
        P1,Q1 = deriv(a,self.z)
        g = 4*abs((P1*Q-P*Q1)/S)**2
        p = 4*(ell*k)**2*abs(P*Q/S)**2
        bal = np.sum(self.w*p)/A
        first = abs(np.sum(self.w*self.z*g))/A
        out = dict(t=t,coeff=[[v.real,v.imag] for v in a],balance=bal,first=first,
                   singular=np.linalg.svd(mass,compute_uv=False)[-1],
                   rate=np.linalg.solve(mass,rhs)[1].imag)
        ratios = [a[j]*factorial(j)/(1j*t)**j for j in range(1,n-1)] if t else []
        out['ratios'] = [[v.real,v.imag] for v in ratios]
        return out


def deriv(a,z):
    P1 = sum(j*a[j]*z**(j-1) for j in range(1,n-1))
    Q1 = n*z**(n-1)+sum((n+j)*val*z**(n+j-1) for j,val in zip(js[n-1:],a[n-1:]) if n+j)
    return P1,Q1


def shell(a,t,M):
    results = []
    pred = 8*pi*k**2*ell**4*abs(a[n-2])**2
    for logR in (12.,16.):
        R = np.exp(logR)
        z = R*np.exp(2j*pi*np.arange(M)/M)
        P = sum(a[j]*z**j for j in range(n-1))
        Q = z**n+sum(val*z**(n+j) for j,val in zip(js[n-1:],a[n-1:]))
        S = abs(P)**2+abs(Q)**2
        P1,Q1 = deriv(a,z)
        g = 4*abs((P1*Q-P*Q1)/S)**2/ell**2
        p = 4*k**2*abs(P*Q/S)**2
        coeff = 2*pi*(R*ell)**4*np.mean(g+p)
        results.append(dict(t=t,logR=logR,coeff=coeff,pred=pred))
    return results


def solve(N,M,num):
    F = System(N,M)
    a0 = np.zeros(len(js),dtype=complex)
    a0[0] = 1.
    rows = [F.snapshot(a0,0.)]
    tails = shell(a0,0.,M)
    for sg in (-1,1):
        a = a0.copy()
        h = sg*.08/num
        for i in range(1,num+1):
            a = F.advance(a,h)
            if i in (num//4,num//2,num):
                rows.append(F.snapshot(a,i*h))
        if sg>0:
            tails.extend(shell(a,.08,M))
    return dict(N=N,M=M,num=num,rows=rows,tails=tails)


def compute():
    # Angles in turns, within the tube cap 3. Lost paths may have contributed 3.
    tests = []
    for loss in (0.,.08):
        low = 1-1.e-6
        part = (1.5-3*loss-low*(1-loss))/(3-low)
        tests.append(dict(loss=loss,full=part,old=(1.5-3*loss-1)/2,lower=(1.5-2*loss-1)/2,
                          average=part*3+(1-loss-part)*low+loss*3))
    return dict(runs=[solve(*g) for g in grids],tests=tests)


def audit(data):
    a,b = data['runs']
    rows = a['rows']+b['rows']
    small = [abs(complex(*v)-1) for r in rows if abs(r['t'])==.02 for v in r['ratios']]
    require(max(small)<.01 and min(r['singular'] for r in rows)>1.e-5,'edge')
    require(all(abs(s['rows'][0]['rate']-1)<1.e-6 for s in [a,b]),'direction')
    delta = max(np.max(abs(np.array(r['coeff'])-np.array(s['coeff'])))
                for r,s in zip(a['rows'],b['rows']))
    bal = max(abs(r['balance']-1) for r in rows)
    first = max(r['first'] for r in rows)
    require(delta<1.e-6 and bal<1.e-5 and first<1.e-5,'budget')
    require(all(s['tails'][0]['coeff']<1.e-10 and s['tails'][-1]['pred']>0 and
                abs(s['tails'][-1]['coeff']/s['tails'][-1]['pred']-1)<.01 for s in (a,b)),'width')
    require(all(abs(r['average']-1.5)<1.e-10 and 0<=r['full']-r['lower']<1.e-5
                for r in data['tests']),'passage')
    return dict(delta=delta,balance=bal,first=first,short=max(small))


def mutations(data):
    for i in range(5):
        d = deepcopy(data)
        r = d['runs'][1]
        if i==0:
            r['rows'][1]['ratios'][-1][0]=0
        elif i==1:
            r['rows'][0]['rate'] *= -1
        elif i==2:
            r['rows'][0]['balance']=0
        elif i==3:
            r['tails'][-1]['coeff']=0
        else:
            d['tests'][1]['lower']=.25
        yield d
