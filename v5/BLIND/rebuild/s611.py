from copy import deepcopy
import numpy as np
from math import pi, atan2, sin, cos, sqrt

WORDS={'+':(1,1j,-1,-1j),'-':(1j,1,-1j,-1),'0':(1,-1,1j,-1j),'none':()}
N,E,H=np.eye(3)


def need(x,key):
    if not x:
        raise ValueError(key)


def arc(d,s):
    return np.outer(np.cos(s),N)+np.outer(np.sin(s),d.real*E+d.imag*H)


def solve(n,delta,angle,word,retrace=False):
    # Angle is in quarter-turns.
    w=(1,1j,-1)[angle]
    ds=2*pi/n
    u=ds*np.arange(n+1)
    if retrace:
        c=arc(1,delta*np.minimum(u,2*pi-u))
    else:
        axis=sqrt(1-delta**2)*N+delta*H
        c=np.outer(np.cos(u),N)+np.outer(np.sin(u),np.cross(axis,N))
        c+=np.outer(1-np.cos(u),axis)*np.dot(axis,N)
    q=n//4
    left=[arc(d,u[:-1]) for d in WORDS[word]]
    start=len(left)*n
    left.append(arc(w,np.r_[u[:q],u[q::-1]]))
    v=np.concatenate(left)
    m=len(v)-1
    grid=np.empty((n+1,m+1,3))
    grid[:,0]=c
    grid[0]=v
    for k in range(2,n+m+1):
        a=np.arange(max(1,k-m),min(n,k-1)+1)
        b=k-a
        x=grid[a-1,b-1]
        y=grid[a,b-1]+grid[a-1,b]
        t=2*np.einsum('ij,ij->i',x,y)/np.einsum('ij,ij->i',y,y)
        grid[a,b]=y*t[:,None]-x
    unit=np.max(abs(np.einsum('ijk,ijk->ij',grid,grid)-1))
    path=grid[:,start]
    D=grid[-1,start:]
    back=np.max(abs(path-grid[:,m]))
    t=w.real*E+w.imag*H
    h=np.cross(N,t)
    curvature=0.
    for x,y in zip(path[:-1],path[1:]):
        cs=np.dot(x,y)
        sn=np.linalg.norm(y-cs*x)
        curvature+=np.dot(h,y)*(atan2(sn,cs)/sn if sn else 1.)
        h=h-(x+y)*(np.dot(h,y)/(1+cs))
    y=np.dot(D[q],h)
    return dict(Y=float(y),K=float(curvature),unit=float(unit),back=float(back),
                mid=path[n//2].tolist(),returnD=float(np.max(abs(D-D[::-1]))))


def advance(rhs,x,h):
    a=rhs(x)
    b=rhs(x+h*a/2)
    c=rhs(x+h*b/2)
    d=rhs(x+h*c)
    return x+(h/6)*(a+2*b+2*c+d)


def develop(n,delta,angle,word):
    ds=2*pi/n
    u=np.arange(n+1)*ds
    init=delta*np.exp(1j*sqrt(1-delta**2)*u)
    a=init
    def rate(z):
        f=z.real*direction.imag-z.imag*direction.real
        integ=np.empty(n+1)
        integ[0]=0
        integ[1:]=np.cumsum(f[1:]+f[:-1])*ds*.5
        return 1j*z*integ
    for direction in WORDS[word]:
        for _ in range(n):
            a=advance(rate,a,ds)
    twist=np.angle(a[n//2]/init[n//2])/(8*pi*pi*delta**2)
    direction=(1,1j,-1)[angle]
    def curvature(z):
        f=z.imag*direction.real-z.real*direction.imag
        return (np.sum(f)-(f[0]+f[-1])/2)*ds
    k=curvature(a)
    def rhs(z):
        p,t,h=z[-3:].real
        cur=curvature(z[:-3])
        return np.r_[rate(z[:-3]),t,-p+cur*h,-cur*t]
    # Only the component on the initial normal is needed.
    state=np.r_[a,0.,0.,1.]
    for _ in range(n//4):
        state=advance(rhs,state,ds)
    return dict(K=float(k),Y=float(state[-3].real),twist=float(twist))


def pair(fn,n,delta,angle):
    v=[fn(n,delta,angle,key) for key in ('+','-','none')]
    den=-4*pi**3*delta**3
    r=dict(n=n,delta=delta,angle=angle,plus=v[0],minus=v[1],blank=v[2])
    for key in ('Y','K'):
        p,m,b=[d[key] for d in v]
        r[key]=(p-m)/(2*den)
        r[key+'p']=(p-b)/den
        r[key+'m']=(m-b)/den
    return r


def compute():
    cases=[(n,d,0) for d in (.02,.01,.005) for n in (64,128,256)]
    cases.extend([(128,.005,1),(128,.005,2)])
    direct=[pair(solve,*args) for args in cases]
    dev=[pair(develop,*args) for args in cases if args[0]>=128]
    return dict(direct=direct,dev=dev,undo=solve(128,.01,0,'0'),
                fold=solve(128,.01,0,'+',True),plain=solve(128,.01,0,'none',True))


def audit(data):
    a=data['direct']
    b=data['dev']
    need(len(a)==11 and len(b)==8,'rows')
    scans=[row[k] for row in a for k in ('plus','minus','blank')]
    scans.extend(data[k] for k in ('undo','fold','plain'))
    limits={key:max(r[key] for r in scans) for key in ('unit','back','returnD')}
    need(max(limits.values())<1.e-8,'transport')
    for key in ('K','Y'):
        for j in (2,5,8):
            need(abs(a[j][key]-a[j-1][key])<.02,'mesh')
            need(abs(a[j][key]-b[2*(j//3)+1][key])<.02,'method')
        for row in (a[8],b[5]):
            need(abs(row[key]-1)<.04,'coefficient')
            need(max(abs(row[key+'p']-1),abs(row[key+'m']+1))<.06,'blank')
        for row in a[-2:]+b[-2:]:
            need(abs(row[key]-cos(row['angle']*pi/2))<.05,'turn')
        need(abs(data['undo'][key]-a[4]['blank'][key])<1e-8,'undo')
        need(max(abs(data[name][key]) for name in ('fold','plain'))<1e-8,'fold')
    for name,value in [('plus',1),('minus',-1)]:
        need(abs(b[5][name]['twist']-value)<.05,'twist')
    gap=float(np.linalg.norm(np.array(data['fold']['mid'])-data['plain']['mid']))
    need(gap>1e-6,'intermediate')
    return dict(**limits,foldGap=gap,grid=max(abs(a[j][k]-a[j-1][k])
                for j in (2,5,8) for k in ('K','Y')))


def mutations(data):
    for i in range(5):
        d=deepcopy(data)
        if i==0:
            d['direct'][8]['Y']*=-1
        if i==1:
            d['dev'][5]['plus']['twist']=0
        if i==2:
            d['undo']['K']=1.
        if i==3:
            d['fold']['mid']=d['plain']['mid']
        if i==4:
            d['direct'][2]['minus']['back']=.1
        yield d
