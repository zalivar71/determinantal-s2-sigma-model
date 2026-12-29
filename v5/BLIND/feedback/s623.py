from copy import deepcopy
from math import pi
import numpy as np


def mesh(n,a,b):
    x,w=np.polynomial.legendre.leggauss(n)
    return (a+b)/2+x*((b-a)/2), w*((b-a)/2)


def wave(n,L):
    T,v,a,beta=4.,.2,.4,.6
    b=np.sqrt(1-a*a)
    volume=4*pi*L**3/3
    t,wt=mesh(n,0.,T)
    y,wy=mesh(n,-L,L)
    wy=wy*pi*(L*L-y*y)
    mu,ws=mesh(n,-1.,1.)
    ws=ws*2*pi*L*L

    def fields(time,z):
        arg=1.7*((1-v)*time-z)+.3
        F=.25*np.sin(arg)
        f=.25*1.7*np.cos(arg)
        M=(beta*(time-T/2)-z)*f+F
        return f,-f*M

    f0,d0=fields(0.,y)
    ft,dt=fields(T,y)
    f,_=fields(t[:,None],y)
    fw,dw=fields(t[:,None],L*mu)
    integ=lambda x: np.sum(wt[:,None]*wy*x)
    wall=lambda x: np.sum(wt[:,None]*ws*x)
    Q0=np.sum(wy*(f0-a/b))
    QT=np.sum(wy*(ft-a/b))
    Qtime=integ(f-a/b)
    energy=integ(1+f*f-1/b)
    flux=mu*(fw-v*(fw-a/b))
    flow=wall(flux)
    first=wall((T-t[:,None])*flux)
    end=T*np.sum(wy*ft*(ft-a))
    side=wall((v-1)*mu*t[:,None]*fw*(fw-a))
    dA=T*volume*(1-b)
    read=energy-dA+side-end
    recovered=(read/a+first)/T
    H=integ((1-v-beta)*f*f)
    lids=np.sum(wy*(dt-d0))
    still=wall(mu*dw)
    moving=wall((1-v)*mu*dw)
    return dict(n=n,L=L,volume=volume,Q0=Q0,QT=QT,Qtime=Qtime,energy=energy,
                flow=flow,first=first,end=end,side=side,dA=dA,read=read,
                recovered=recovered,H=H,lids=lids,still=still,moving=moving)


def hidden(n,sgn):
    radius=.15
    a=1e-7
    r,w=mesh(n,0.,radius)
    g=np.exp(1-1/(1-(r/radius)**2))
    p=sgn*.01*g
    v=p/np.sqrt(1+p*p)
    D=1-v*v
    integ=lambda x: np.sum(4*pi*r*r*w*x)
    shift=4*pi*a/(3*np.sqrt(1-a*a))
    return dict(n=n,sgn=sgn,Q=integ(v/np.sqrt(D))-shift,Qquiet=integ(p),
                E=integ(np.sqrt(1+p*p)-1),direct=integ(v*p+np.sqrt(D)-1),
                Dmin=np.min(D),gap=1-radius-1.6/2)


def compute():
    margins=[]
    for T in (2.1,2.01,2.001):
        beta=(1+2/T)/2
        margins.append(dict(T=T,beta=beta,mu=(1-beta)/2,nu=(beta*T/2-1)/2))
    return dict(wave=[wave(n,L) for n in (12,24,48) for L in (.9,1.,1.1)],
                hidden=[hidden(n,sgn) for n in (64,128,256) for sgn in (1,-1)],
                margins=margins)


def need(test,label):
    if not test:
        raise ValueError(label)


def audit(d):
    w,h,m=d['wave'],d['hidden'],d['margins']
    need((len(w),len(h),len(m))==(9,6,3),'count')
    err,small=0.,0.
    for r in w[3:]:
        err=max(err,abs(r['Q0']-r['QT']-r['flow']),abs(r['read']-.4*r['Qtime']),
                abs(r['read']-r['energy']+r['dA']-r['side']+r['end']),
                abs(r['Q0']-r['recovered']),abs(r['H']-r['lids']-r['moving']))
        need(min(abs(r['end']),abs(r['side']),abs(r['H']-r['lids']-r['still']))>.001,
             ('omissions',r['end'],r['side'],r['moving']-r['still']))
    for x,y in zip(w[3:6],w[6:]):
        err=max(err,max(abs(x[k]-y[k]) for k in x if k!='n'))
    need(err<2e-10,('wave',err))
    offset=abs(w[-1]['Q0']/w[-1]['volume']-w[-3]['Q0']/w[-3]['volume'])
    need(offset>.0001,('window',offset))
    for r in h[2:]:
        need(r['Q']*r['sgn']>0 and r['Qquiet']*r['sgn']>0 and r['Dmin']>0
             and r['gap']>0,'hidden signs')
        small=max(small,abs(r['E']-r['direct']),
                  abs(r['Q']-r['Qquiet']+4*pi*1e-7/(3*np.sqrt(1-1e-14))))
    for x,y in zip(h[2:4],h[4:]):
        small=max(small,max(abs(x[k]-y[k]) for k in ('E','direct','Q','Qquiet')))
    for x,y in zip(h[2::2],h[3::2]):
        small=max(small,abs(x['E']-y['E']),abs(x['Qquiet']+y['Qquiet']))
    need(small<2e-12,('hidden',small))
    for r in m:
        need(min(r['nu'],r['mu'])>0,'margin')
    return dict(err=err,small=small,offset=offset)


def mutations(d):
    for group,key in [('wave','read'),('wave','moving'),('hidden','Q'),('margins','nu')]:
        dd=deepcopy(d)
        row=dd[group][-1]
        if group=='wave':
            row[key]+=.1
        else:
            row[key]*=-1
        yield dd
