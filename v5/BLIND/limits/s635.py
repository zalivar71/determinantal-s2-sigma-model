from copy import deepcopy
from functools import lru_cache
import numpy as np

pi=np.pi
angles=(-1.,0.,1.,.37)
cases=((.25,1.),(.125,1.),(.25,.7))


@lru_cache(None)
def rule(n):
    z,w=np.polynomial.legendre.leggauss(n)
    d=1-z*z
    H=np.exp(1-1/d)
    a=-2*z/d**2
    return z,w,H,H*a,H*(a*a-2/d**2-8*z*z/d**3)


def prepare(n,width,ratio):
    z,w,H,dh,_=rule(n)
    r=np.array([2.,3.,5.,6.])[:,None]+width*z
    g=np.array([-1.,1.,-ratio,ratio])[:,None]*dh/width
    eps=.01
    P=-2*eps*g/r
    Q=4*pi*width*np.sum(w*r**2*P,axis=1)
    E=[]
    for c in angles[:3]:
        t=np.array([1.,1.,c,c])[:,None]
        j=np.array([0.,0.,np.sqrt(1-c*c),np.sqrt(1-c*c)])[:,None]
        E.append(4*pi*width*np.sum(w*r*r*(np.sqrt(1+(P*t)**2+(P*j)**2)-1)))
    return dict(n=n,width=width,ratio=ratio,QF=sum(Q[:2]),QG=sum(Q[2:]),E=E)


def jet(f,fp,fpp,r,m):
    return f/r,fp/r,m*fp/r-f/r**2,fpp/r,m*fpp/r-fp/r**2,fpp/r-2*m*fp/r**2+2*f/r**3


def source(ju,jv,c):
    u,ut,ur,utt,utr,urr=ju
    v,vt,vr,vtt,vtr,vrr=jv
    tt=ut*ut+vt*vt+2*c*ut*vt
    tr=ut*ur+vt*vr+c*(ut*vr+vt*ur)
    rr=ur*ur+vr*vr+2*c*ur*vr
    def proj(f,ft,fr,ftt,ftr,frr):
        return f*(rr-tt)-tt*ftt+2*tr*ftr-rr*frr
    return proj(*ju),proj(*jv)


def evaluate(n,width,ratio,sign,L=1.,direct=True):
    z,w,H,dh,ddh=rule(n)
    dx=L*width
    weights=pi*dx**2*w[:,None]*w[None,:]
    coef=np.zeros(5)
    raw=np.zeros((4,3))
    for x,g in ((2.,-1.),(3.,1.)):
        for y,j in ((5.,ratio),(6.,-ratio)):
            r=L*((y+width*z[None,:])-sign*(x+width*z[:,None]))/2
            A,gA,hA=(g*H[:,None],g*sign*dh[:,None]/dx,g*ddh[:,None]/dx**2)
            B,gB,hB=(j*H[None,:],j*dh[None,:]/dx,j*ddh[None,:]/dx**2)
            def integ(f):
                return np.sum(weights*f)
            K=integ(A**2*B**2/r**5)
            D0=integ(-4*gA**2*gB**2/r**3+4*(gA**2*B**2+A**2*gB**2)/r**5-9*A**2*B**2/r**7)
            f1=integ(8*A*B*(gA**2/r**5-A**2/r**7))
            g1=integ(8*A*B*(gB**2/r**5-B**2/r**7))
            D2=integ(-3*A**2*B**2/r**7)
            coef+=np.array([D0,f1,g1,D2,K])
            if not direct:
                continue
            U=jet(A,gA,hA,r,-1)
            V=jet(B,gB,hB,r,1)
            zero=(0.,)*6
            su=source(U,zero,0.)[0]
            sv=source(V,zero,0.)[0]
            for i,c in enumerate(angles):
                su1,sv1=source(U,V,c)
                raw[i]+=np.array([integ(2*r*gA*(su1+c*sv1-su)),
                                  integ(2*r*gB*(sv1+c*su1-sv)),
                                  integ(2*r*gA*c*sv)])
    d0,f1,g1,d2,k=coef
    rec=dict(n=n,width=width,ratio=ratio,side=sign,C0=d0+k,C1=f1+g1,
             C2=d2-k,K=k,F1=f1,G1=g1,D0=d0,D2=d2)
    if direct:
        rec.update(F=raw[:,0].tolist(),G=raw[:,1].tolist(),overlap=raw[:,2].tolist())
    return rec


def vector(r):
    return np.array([r['C0'],r['C1'],r['C2']])


def poly(b,c):
    return b[0]+c*(b[1]+c*b[2])


def scale(pair):
    r=pair[0]
    L=2*np.sqrt(max(-s['D0']/s['K'] for s in pair))
    check=[vector(evaluate(192,r['width'],r['ratio'],i,L,False))*L**5 for i in (-1,1)]
    b=sum(check)
    disc=b[1]**2-4*b[2]*b[0]
    lo=(-b[1]+np.sqrt(disc))/(2*b[2])
    hi=(-b[1]-np.sqrt(disc))/(2*b[2])
    return dict(width=r['width'],ratio=r['ratio'],L=L,low=lo,high=hi,
                scaled=[y.tolist() for y in check],
                split=poly(check[0],hi)-poly(check[0],lo))


def compute():
    initial=[]
    rows=[]
    scales=[]
    for width,ratio in cases:
        for n in (48,96,192):
            initial.append(prepare(n,width,ratio))
            rows.extend(evaluate(n,width,ratio,i) for i in (-1,1))
        scales.append(scale(rows[-2:]))
    return dict(initial=initial,rows=rows,scales=scales)


def need(x,key):
    if not x:
        raise ValueError(key)


def diagnostics(r):
    b=vector(r)
    F,G,O=(np.array(r[k]) for k in ('F','G','overlap'))
    c=np.array(angles)
    err=max(abs(F-poly(b,c)).max(),abs(F+G).max(),abs(O-c*r['G1']).max())
    even=.5*(F[0]+F[2])-F[1]
    return err/(1+abs(b).max()),abs(even/r['C2']-1)


def audit(d):
    need(len(d['rows'])==18 and len(d['scales'])==3 and len(d['initial'])==9,'cases')
    results=[]
    for m,(width,ratio) in enumerate(cases):
        start=d['initial'][3*m+2]
        need(max(abs(start['QF']),abs(start['QG']),np.ptp(start['E']))<2e-9,'initial')
        rows=d['rows'][6*m:6*m+6]
        pair=rows[-2:]
        errs=[]
        even=[]
        changes=[]
        for i,r in enumerate(pair):
            s=rows[i+2]
            err,e=diagnostics(r)
            errs.append(err)
            even.append(e)
            need(err<2e-7 and e<.001,'direct')
            old,new=[np.r_[vector(y),y['F'],y['G'],y['overlap'],y['F1'],y['G1'],y['K']]
                     for y in (s,r)]
            delta=abs(old-new).max()/(1+abs(vector(r)).max())
            changes.append(delta)
            need(delta<2e-7,'quadrature')
            need(r['C2']<0 and r['K']>0 and all(r['side']*r[k]>0 for k in ('C1','F1','G1')),'sign')
            c=np.clip(-r['C1']/(2*r['D2']),-1,1)
            need(poly([r['D0'],r['C1'],r['D2']],c)<0,'determinant')
        p,q=pair
        need(p['C1']+q['C1']>0,'sum')
        determinant=p['C1']*q['C2']-q['C1']*p['C2']
        need(determinant>0,'inverse')
        observed=((p['F'][3]-p['F'][1])*q['C2']-(q['F'][3]-q['F'][1])*p['C2'])/determinant
        need(abs(observed-.37)<1e-5,'read')
        rec=d['scales'][m]
        L=rec['L']
        expected=np.array([[r['D0']+L**2*r['K'],r['C1'],r['D2']-L**2*r['K']] for r in pair])
        norm=1+abs(expected).max()
        serr=abs(expected-np.array(rec['scaled'])).max()/norm
        need(serr<2e-7,'scale')
        lo,hi=rec['low'],rec['high']
        need(-1<lo<0<hi<1,'roots')
        residual=max(abs(poly(expected.sum(axis=0),c)) for c in (lo,hi))/norm
        gap=poly(expected[0],hi)-poly(expected[0],lo)
        need(residual<1e-10 and abs(gap)>1e-10*norm and abs(gap-rec['split'])<2e-7*norm,'split')
        results.append(dict(width=width,ratio=ratio,source=max(errs),even=max(even),grid=max(changes),
                            det=determinant,read=observed,scale=serr,residual=residual))
    return dict(checks=results)


def mutations(d):
    for i in range(4):
        t=deepcopy(d)
        row=t['rows'][-1]
        if i==0:
            row['C2']*=-1
        if i==1:
            row['overlap']=[0.]*4
        if i==2:
            row['G']=row['F'].copy()
        if i==3:
            t['scales'][0]['low']=t['scales'][0]['high']
        yield t
