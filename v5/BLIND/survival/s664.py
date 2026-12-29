import os
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS',
             'VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name]='1'
import json
from pathlib import Path
from copy import deepcopy
import numpy as np
from scipy.linalg import solve_banded

mesh=[32,64,128]
ns=[8,16,32,64]
radii=[1.,1.5,2.]
signs=[-1,1]
cases=['one','n']
alpha=.47
slow=.625
nodes=64


def require(value,name):
    if not value:
        raise ValueError(name)


def profile(j,end):
    r=np.arange(1,end*j,dtype=float)/j
    op=np.zeros((3,len(r)))
    op[0,1:]=-j*j-j/(2*r[:-1])
    op[1]=2*j*j+1+r**-2
    op[2,:-1]=-j*j+j/(2*r[1:])
    x=r*np.exp(-r*r/6)
    x/=x.max()
    for iteration in range(1,401):
        z=solve_banded((1,1),op,x**3)
        new=z/z.max()
        err=float(np.max(np.abs(new-x)))
        x=new
        if err<1.e-12:
            break
    x=x/np.sqrt(z.max())
    xp=np.gradient(np.r_[0.,x,0.],1/j)[1:-1]
    weight=2*np.pi*r/j
    mass=np.sum(weight*x**2)
    kin=np.sum(weight*(xp**2+(x/r)**2))
    quart=np.sum(weight*x**4)
    var=np.sum(weight*(x*r)**2)/(2*mass)
    frac=np.trapezoid((weight*x**2)[j-1:2*j])/mass
    return dict(j=j,end=end,iteration=iteration,err=err,mass=float(mass),var=float(var),
                dK=float(kin/mass-1),d4=float(quart/(2*mass)-1),
                frac=float(frac),peak=float(x.max()),low=float(x.min())),(r,x,xp)


def sample(profile,n,case,rho,sign,drift):
    r,v,dv=profile
    i=int(rho*mesh[-1])-1
    require(r[i]==rho,'index')
    q,dq=v[i],dv[i]
    ddq=(1+rho**-2)*q-q**3-dq/rho
    eps=1/n
    e2=eps**2
    k=1 if case=='one' else n
    g=k*k+.5
    h=k*k/g
    s=slow
    X=rho*np.cos(alpha)+drift*s*s/2
    J=1+e2*X
    tau=2*np.pi*np.arange(nodes)/nodes
    phase=sign*alpha+s/2+drift*(s*X-s**3/6)-tau
    E=np.exp(1j*phase)
    # Components are tau, x, y. Hold spatial coordinates fixed in time derivatives.
    dt=np.array([1.,0.,0.])
    dx=np.array([0.,1.,0.])
    dy=np.array([0.,0.,1.])
    du=dx-drift*e2*s*dt
    dr=np.cos(alpha)*du+np.sin(alpha)*dy
    tangent=-np.sin(alpha)*du+np.cos(alpha)*dy
    outer=np.outer
    ddr=outer(tangent,tangent)/rho-drift*e2**2*np.cos(alpha)*outer(dt,dt)
    da=tangent/rho
    dda=-(outer(tangent,dr)+outer(dr,tangent))/rho**2+drift*e2**2*np.sin(alpha)/rho*outer(dt,dt)
    dph=sign*da+(e2*(.5+drift*(X-s*s/2))-1)*dt+drift*s*dx
    ddph=sign*dda+drift*(e2*(outer(dx,dt)+outer(dt,dx))-e2**2*s*outer(dt,dt))
    z=q*E
    dz=(dq*dr+1j*q*dph)[:,None]*E
    ddz=(ddq*outer(dr,dr)+dq*ddr+1j*dq*(outer(dr,dph)+outer(dph,dr))
         +q*(1j*ddph-outer(dph,dph)))[:,:,None]*E
    c=e2/(48*g)
    f=(z-c*z**3).real
    df=((1-3*c*z*z)*dz).real
    ddf=((1-3*c*z*z)*ddz-6*c*z*dz[:,None,:]*dz[None,:,:]).real
    u=eps*f/np.sqrt(g)
    A=1+h*e2*(e2*(df[1]**2+df[2]**2)-df[0]**2)
    B=1+k*k*np.sin(u)**2/J**2
    F=np.sqrt(B/A)
    dA=2*h*e2*(e2*(df[1]*ddf[1]+df[2]*ddf[2])-df[0]*ddf[0])
    dB=k*k/J**2*(np.sin(2*u)*eps/np.sqrt(g)*df-2*e2/J*np.sin(u)**2*dx[:,None])
    dF=.5*F*(dB/B-dA/A)
    res=F*ddf[0,0]+dF[0]*df[0]-e2*(
        F*(ddf[1,1]+ddf[2,2])+dF[1]*df[1]+dF[2]*df[2]+e2/J*F*df[1]
    )+f*np.sinc(2*u/np.pi)/(J*J*F)
    w=(1+h*e2**2*(df[1]**2+df[2]**2))*F-1
    velocity=(-h*e2*F*df[0]*df[1:]/w).mean(axis=1)
    target=sign*np.array([-np.sin(alpha),np.cos(alpha)])/rho+np.array([s*drift,0.])
    return dict(case=case,n=n,r=rho,sign=sign,res=float(max(abs(res))),A=float(min(A)),
                w=float(min(w)),vx=float(velocity[0]),vy=float(velocity[1]),
                tx=float(target[0]),ty=float(target[1]),err=float(np.linalg.norm(velocity-target)))


def spread(profile,beta):
    r,v,_=profile
    L=1+4*beta
    angles=np.arange(nodes)*2*np.pi/nodes
    X=L*r[:,None]*np.cos(angles)
    Y=L*r[:,None]*np.sin(angles)
    # pull the scaled polar grid along the exact dilation
    Z=v[:,None]/L*np.exp(1j*(angles+beta*(X*X+Y*Y)/(2*L)+2/L))
    weight=L**2*r[:,None]*abs(Z)**2
    mass=weight.sum()
    return dict(beta=beta,L=L,vx=float(np.sum(weight*X**2)/mass),
                vy=float(np.sum(weight*Y**2)/mass))


def compute():
    summary=[]
    for j in mesh:
        row,points=profile(j,18)
        summary.append(row)
    summary.append(profile(mesh[-1],22)[0])
    trials=[]
    for case in cases:
        for n in ns:
            for rho in radii:
                for sign in signs:
                    r=sample(points,n,case,rho,sign,1)
                    weak=sample(points,n,case,rho,sign,0)
                    r.update(omit=weak['res'],A=min(r['A'],weak['A']),w=min(r['w'],weak['w']))
                    trials.append(r)
    return dict(profile=summary,grid=points[1].tolist(),test=trials,
                spread=[spread(points,b) for b in (-.125,.125)])


def audit(d):
    rows=d['profile']
    require([(r['j'],r['end']) for r in rows]==[(j,18) for j in mesh]+[(128,22)],'mesh')
    a,b,c,z=rows
    require(all(r['low']>0 and r['peak']>1 and r['err']<1e-12 and
                r['iteration']<=400 for r in rows),'profile')
    ratio=abs((a['mass']-b['mass'])/(b['mass']-c['mass']))
    edge=max(abs(z[x]/c[x]-1) for x in ('mass','var'))
    step=max(abs(b[x]/c[x]-1) for x in ('mass','var'))
    require(3<ratio<5 and edge<1e-5 and step<.001 and c['frac']>.02 and
            max(abs(c['dK']),abs(c['d4']))<.001,'normalization')
    require(len(d['grid'])==mesh[-1]*18-1 and max(d['grid'])==c['peak'],'grid')
    tests=d['test']
    require([(r['case'],r['n'],r['r'],r['sign']) for r in tests]==
            [(k,n,t,j) for k in cases for n in ns for t in radii for j in signs],'layout')
    require(min(min(r['A'],r['w']) for r in tests)>0,'positive')
    out=[]
    for case in cases:
        errors=[]
        missing=[]
        for n in ns:
            group=[r for r in tests if r['case']==case and r['n']==n]
            errors.append(max(r['res'] for r in group))
            missing.append(max(r['omit'] for r in group))
            vel=max(np.hypot(r['vx']-r['tx'],r['vy']-r['ty']) for r in group)
            out.append(dict(case=case,n=n,res=errors[-1],omit=missing[-1],vel=float(vel)))
        require(all(12<x/y<20 for x,y in zip(errors[-3:],errors[-2:])),'order')
        require(all(3<x/y<5 for x,y in zip(missing[-3:],missing[-2:])) and
                missing[-1]>50*errors[-1],'curvature')
        require(vel<.01 and all(r['sign']*r['vy']>0 for r in group),'flow')
    first,last=d['spread']
    require(all(abs(r[key]/(r['L']**2*c['var'])-1)<1e-10 for r in (first,last)
                for key in ('vx','vy')) and abs(last['vx']/first['vx']-9)<1e-9,'width')
    return dict(ratio=ratio,edge=edge,step=step,errors=out)


def mutations(data):
    for group,key,value in [('profile','d4',.5),('test','res',1.)]:
        d=deepcopy(data)
        d[group][-2][key]=value
        yield d
    d=deepcopy(data)
    for r in d['test']:
        if r['n']==ns[-1]:
            r['omit']=r['res']
    yield d
    d=deepcopy(data)
    d['test'][-1]['vy']*=-1
    yield d
    d=deepcopy(data)
    d['spread'][1]['vx']=d['spread'][0]['vx']
    yield d
