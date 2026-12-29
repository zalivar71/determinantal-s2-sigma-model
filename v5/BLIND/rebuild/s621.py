from copy import deepcopy
from math import pi
import numpy as np


def mesh(n,a,b):
    x,w=np.polynomial.legendre.leggauss(n)
    return (a+b)/2+x*((b-a)/2),w*((b-a)/2)


def prof(x,c,h):
    u=(x-c)/h
    d=1-u*u
    f=np.exp(1-1/d)
    g=-2*u/d**2
    return f,f*g/h,f*(g**2-2/d**2-8*u*u/d**3)/h**2


def edges(n):
    r,wr=mesh(n,1.8,2.6)
    z,wz=mesh(n,-1.,1.)
    weights=(r*wr)[:,None]*wz
    r=r[:,None]
    F,Fr,Frr=prof(r,2.2,.4)
    h,hz,hzz=prof(z,0.,1.)
    b,s,beta=.8,.4,.7
    w=F*h
    angle=2
    dr=Fr*h
    ex=np.exp(s*(r*r-9))
    a=F/ex
    ar=Fr/ex-2*s*r*a
    arr=Frr/ex-4*s*r*ar-(2*s+(2*s*r)**2)*a
    def norm2(x):
        return float(np.sum(weights*np.abs(x)**2))
    for v in (0.,b,1.3):
        for m in (0.,.6):
            zz=(b*b-v*v)*hzz-2j*beta*v*hz+(beta**2-m**2)*h
            direct=norm2(ex*(a*zz+b*b*(arr+ar/r-angle**2*a/r**2)*h))
            sym=F*zz+b*b*(Frr+Fr/r-angle**2*F/r**2+4*s*s*r*r*F)*h
            skew=-4*b*b*s*(r*dr+w)
            grad=8*b**4*s*(norm2(dr)+norm2(angle*w/r))
            last=32*b**4*s**3*norm2(r*w)
            total=norm2(sym)+norm2(skew)+grad+last
            yield dict(n=n,v=v,m=m,direct=direct,total=total,drop=total-last,
                       grad=grad,last=last)


def frames(n,k,l):
    rr,wr=mesh(n,0.,1.)
    cc,wc=mesh(k,-1.,1.)
    ph=np.arange(l)*2*pi/l
    weights=(wr*rr**2)[:,None,None]*wc[None,:,None]*(2*pi/l)
    t=rr[:,None,None]*np.sqrt(1-cc**2)[None,:,None]
    x,y,z=t*np.cos(ph),t*np.sin(ph),rr[:,None,None]*cc[None,:,None]
    q=rr[:,None,None]**2
    d=1-q
    f=np.exp(1-1/d)
    fp=-f/d**2
    fpp=f*(d**(-4)-2*d**(-3))
    a,b=x*x-y*y,2*x*y
    A,B=a*f,b*f
    ax,ay,az=2*x*(f+a*fp),2*y*(-f+a*fp),2*z*a*fp
    bx,by,bz=2*y*f+2*x*b*fp,2*x*f+2*y*b*fp,2*z*b*fp
    norm=ax**2+ay**2+az**2
    dot=ax*bx+ay*by+az*bz
    proj=x*ax+y*ay+z*az
    hess=(2*f*(ax**2-ay**2)+4*fp*(2*x*ax-2*y*ay)*proj
          +a*(2*fp*norm+4*fpp*proj**2))
    lap=a*(14*fp+4*q*fpp)
    da,db=x*ay-y*ax,x*by-y*bx
    def integ(x):
        return float(np.sum(x*weights))
    C=integ(A*A)
    for delta in [0.,1/16,-1/16,1/64,-1/64,1/256,-1/256]:
        fac=1+delta**2*norm
        g=np.sqrt((1+B*B)/fac)
        vt=B/g
        pt=delta*g*(lap+B*dot/(1+B*B)-delta**2*hess/fac)
        work=integ(np.sqrt((1+B*B)*fac)-1)
        J=integ(-delta*B*da)
        omega=-integ((1+B*B)*vt*delta*da+pt*db)/integ((1+B*B)*(delta*da)**2+db*db)
        byparts=2*delta*integ((1+B*B)*B*vt+g*norm)/(4*integ(A*A+delta**2*(1+B*B)*B*B))
        err2=integ((1+B*B)*(vt+omega*delta*da)**2+(pt+omega*db)**2)
        axis=integ(B*vt)/(2*delta*C) if delta else None
        yield dict(n=n,k=k,l=l,delta=delta,C=C,work=work,J=J,omega=omega,
                   axis=axis,byparts=byparts,err2=err2,
                   scaled=omega/delta if delta else 0.,turn=axis*delta if delta else 0.)


def compute():
    return dict(edge=[r for n in (64,128,256) for r in edges(n)],
                frame=[r for args in ((32,12,24),(64,20,40),(128,32,64)) for r in frames(*args)])


def need(test,label):
    if not test:
        raise ValueError(label)


def audit(d):
    res=dict(edge=0.,frame=0.)
    def test(name,a,b):
        err=abs(a-b)/(abs(b) if name=='edge' else max(1.,abs(b)))
        need(err<(2e-7 if name=='edge' else 2e-6),(name,a,b,err))
        res[name]=max(err,res[name])
    e,f=d['edge'],d['frame']
    need(len(e)==18 and len(f)==21,'count')
    for r in e[6:]:
        test('edge',r['direct'],r['total'])
        need((r['total']-r['drop'])/r['direct']>.001,'lost term')
    for a,b in zip(e[6:12],e[12:]):
        test('edge',a['direct'],b['direct'])
    for i in (7,14):
        rows=f[i:i+7]
        z=rows[0]
        need(z['axis'] is None and z['omega']==0.,'axis at zero')
        test('frame',z['err2'],z['C'])
        for r in rows:
            test('frame',r['omega'],r['byparts'])
            test('frame',r['J'],2*r['delta']*r['C'])
            if r['delta']:
                test('frame',r['scaled'],r['byparts']/r['delta'])
        for a,b in zip(rows[1::2],rows[2::2]):
            test('frame',a['axis'],-b['axis'])
            test('frame',a['omega'],-b['omega'])
            test('frame',a['work'],b['work'])
    for a,b in zip(f[7:14],f[14:]):
        for key in ('C','work','J','err2','turn','scaled'):
            test('frame',a[key],b[key])
    res['axis_ratio']=abs(f[-2]['axis']/f[-6]['axis'])
    res['pair_ratio']=abs(f[-6]['omega']/f[-2]['omega'])
    need(min(res['axis_ratio'],res['pair_ratio'])>10.,'scale')
    return res


def mutations(d):
    for name,i,key in [('edge',-1,'direct'),('edge',-1,'drop'),('frame',-1,'omega'),('frame',14,'axis')]:
        dd=deepcopy(d)
        row=dd[name][i]
        if key=='drop':
            row[key]=row['total']
        elif key=='axis':
            row[key]=0.
        else:
            row[key]+=1.
        yield dd
