from copy import deepcopy
from math import pi, sqrt, sin, exp, log, tanh, hypot
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.optimize import brentq

n,j = 5,7
L = sqrt(n**3*sin(pi/n)/pi)
bounds = [(.1,35.),(.05,55.)]
steps = [512,1024]
dh = 1e-5


def require(test, name):
    if not test:
        raise ValueError(name)


def branch(m,k,edge,left,N=0,join=None):
    t = k*k
    x0 = log(edge/L)
    xc = log(join if join is not None else (1.5 if m==1 else 1.))
    def rhs(x,pair):
        u,p = pair
        y = L*exp(x)
        c = tanh(n*x)
        s2 = 1-c*c
        qi = 1+t*n*n*s2/(y*y)
        C = n*c-j-m*t*n*s2
        V = 2*m*c-m*m*(1+t*s2)
        return (qi*p-C*u,C*p+y*y*V*u)
    slope = abs(j+n) if left else (-edge-.5 if m==1 else -abs(j-n))
    c = tanh(n*x0)
    s2 = 1-c*c
    p0 = (slope+n*c-j-m*t*n*s2)/(1+t*n*n*s2/edge**2)
    grid = np.linspace(x0,xc,N+1) if N else [xc]
    sol = solve_ivp(rhs,(x0,xc),[1.,p0],t_eval=grid,method='DOP853',
                    rtol=2e-12,atol=2e-13)
    require(sol.success,'integrator')
    u,p = sol.y
    size = hypot(u[-1],p[-1])
    return sol.t,u/size,p/size


def mismatch(k,m,edges,join=None):
    _,a,b = branch(m,k,edges[0],True,join=join)
    _,c,d = branch(m,k,edges[1],False,join=join)
    return float(a[-1]*d[-1]-b[-1]*c[-1])


def find(m,edges):
    l = 0.
    a = mismatch(l,m,edges)
    for end in (1,2,4,8,16):
        for r in np.linspace(l,end,9)[1:]:
            b = mismatch(r,m,edges)
            if a*b<0:
                return brentq(mismatch,l,r,args=(m,edges),xtol=1e-13),[float(l),float(r)]
            l,a = float(r),b
    raise ValueError('bracket')


def check_mode(m,k,edges,N,bracket):
    t = k*k
    left = branch(m,k,edges[0],True,N)
    right = branch(m,k,edges[1],False,N)
    orient = np.sign(left[1][-1]*right[1][-1]+left[2][-1]*right[2][-1])
    totals = np.zeros(10)
    for idx,(x,u,p) in enumerate((left,right)):
        if idx:
            x,u,p = x[::-1],u[::-1]*orient,p[::-1]*orient
        y = L*np.exp(x)
        c = np.tanh(n*x)
        s2 = 1-c*c
        q = 1/(1+t*n*n*s2/y**2)
        h = m*y*y/n
        C = n*c-j-m*t*n*s2
        du = p/q-C*u
        d = du+(n*c-j)*u
        D = du+C*u
        V = 2*m*c-m*m*(1+t*s2)
        def Q3(delta):
            cc = np.tanh(n*(x-delta))
            ss = 1-cc*cc
            qq = 1/(1+t*n*n*ss/y**2)
            gyro = qq**2*cc+(1-qq)*(j+1-qq)/n
            W = 1+qq*t*ss
            return qq*(du+(n*cc-j)*u)**2+y*y*(2*m*gyro-m*m*W)*u**2
        def integral(a):
            return simpson(a,x=x)
        def jump(a):
            return a[-1]-a[0]
        Q2 = integral(q*D**2+y*y*V*u*u)
        Q4 = integral(d*d+y*y*(2*m*c-m*m)*u*u-(1-q)*(d+h*u)**2)
        Q5 = integral(q*(d+h*u)**2+y*y*(2*m*(j+1)/n-m*m*(1+y*y/n**2))*u*u)
        totals += [integral(y*y*u*u),Q2,integral(Q3(0.))-jump(m*t*n*q*s2*u*u),
                   Q4,Q5-jump(h*u*u),jump(p*u),-2*pi*integral(q*q*D*D),
                   pi*integral((Q3(dh)-Q3(-dh))/(2*dh)),
                   -integral((n*n*s2/y**2)*q*q*(d+h*u)**2),
                   jump(y*y*u*u)]
    norm = totals[0]
    totals /= norm
    return dict(m=m,k=k,N=N,edges=list(edges),bracket=bracket,
                match=abs(mismatch(k,m,edges)),err=float(max(abs(totals[1:5]-totals[5]))),
                scale=float(totals[6]),fd=float(totals[7]),
                rel=float(abs(totals[7]/totals[6]-1)),
                slope=float(totals[8]),boundary=float(totals[9]),
                forms=totals[1:6].tolist(),freq=m*(2-m),power=abs(j-n))


def compute():
    rows = []
    for m in (1,2):
        for edge in bounds:
            k,bracket = find(m,edge)
            for N in steps:
                rows.append(check_mode(m,k,edge,N,bracket))
    x = np.linspace(-4.,4.,4097)
    u = 1/np.cosh(n*x)
    zero = float(max(abs(np.gradient(u,x,edge_order=2)+n*np.tanh(n*x)*u)))
    return dict(rows=rows,zero=zero,open=[m*(2-m) for m in (-1,3)])


def audit(data):
    rows = data['rows']
    require(len(rows)==8 and data['open']==[-3,-3] and
            all(r['power']==2 and r['freq']==(1 if r['m']==1 else 0) for r in rows),'threshold')
    require(all(r['err']<1e-5 and r['slope']<0 for r in rows),'coefficient')
    drift = max(abs(rows[i]['k']-rows[i+2]['k']) for i in [0,4])
    require(drift<1e-4 and all(r['match']<1e-7 for r in rows),'matching')
    require(all(r['scale']<0 and r['fd']<0 for r in rows) and
            max(r['rel'] for r in rows if r['edges'][1]==55.)<.01,'scale')
    require(data['zero']<.001,'null')
    return dict(edge=drift,step=max(abs(a['scale']-b['scale']) for a,b in zip(rows[::2],rows[1::2])),
                err=max(r['err'] for r in rows),match=max(r['match'] for r in rows))


def mutations(data):
    for i in range(5):
        d = deepcopy(data)
        r = d['rows'][-1]
        if i==0:
            r['power']=1
        elif i==1:
            r['err']=1.
        elif i==2:
            r['match']=1.
        elif i==3:
            r['scale']*=-1
        else:
            d['zero']=1.
        yield d
