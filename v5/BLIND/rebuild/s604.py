"""FP64 checks of a full initial jet, retarded fields and their local current."""
from copy import deepcopy
import numpy as np
from numpy.polynomial.legendre import leggauss

a, b, speed = .6, .8, .25
m, g = a/b, a/b**2
x, y = .4, -.3
j = np.arange(6)
h = speed*np.cos(j*np.pi/3)
K = -g*speed*(1/(1-speed**2)-1/(1-speed**2/4))


def need(ok,key):
    if not ok:
        raise ValueError(key)


def jet(delta,rot):
    omega = m/np.sqrt(1-speed**2)
    k = omega*speed*np.array([.5, 0., np.sqrt(.75)])
    f = delta/np.sqrt(2.)
    df = f*np.r_[b*omega,-k]
    dphi = np.array([rot,0.,0.,0.])
    Nf, Np = np.array([-np.sin(f),0.,np.cos(f)]),np.array([0.,np.cos(f),0.])
    deriv = np.outer(Nf,df)+np.outer(Np,dphi)
    V, G = deriv[:,0],deriv[:,1:]
    metric = np.diag([-1.,1.,1.,1.])+deriv.T@deriv
    inv = np.linalg.inv(metric)
    D = -np.linalg.det(metric)
    Pi = -np.sqrt(D)*deriv@inv[:,0]
    M = np.eye(3)+G @ G.T
    H = np.sqrt(np.linalg.det(M)+Pi@M@Pi)
    # e2 component of N_mn from the product cos(f)*sin(phi).
    off = -np.sin(f)*(np.outer(df,dphi)+np.outer(dphi,df))
    acc = -np.sum(inv*off)/(np.cos(f)*inv[0,0])
    alt = 2*rot*np.tan(f)*df[0]/(1+df[1:]@df[1:])
    scaled = acc/(b**3*delta**2)
    return dict(delta=delta,a=rot,D=D,inverse=np.linalg.norm(M@Pi/H-V),
                acc=acc,check=abs(acc-alt),scaled=scaled,err=abs(scaled/(g*omega)-1))


def moments(chi):
    vec = speed*np.column_stack((np.zeros(6),np.cos(j*np.pi/3),np.sin(j*np.pi/3)))
    w = 1+h+.5*(-1.)**j*chi
    return dict(chi=chi,total=w.sum(),first=(w@vec).tolist(),
                second=((vec.T*w)@vec).tolist(),third=w@vec[:,1]**3,
                minimum=np.min(1-abs(h)-.5*abs(chi)))


def smooth(z):
    w = np.clip(z, .0001, .9999)
    t = 1/w-1/(1-w)
    r = np.exp(-abs(t))
    return np.where(t>0,r,1.)/(1+r),r*(1/w**2+1/(1-w)**2)/(1+r)**2


def derivative(s,axis,chi,proj,parity,eta):
    # Derivative of the two compact slabs, including the tapered ends.
    label = np.sign(s)
    r = abs(s)
    p,dp = smooth((r-4.5)/.5)
    q,dq = smooth((14-r)/.6)
    if axis==1:
        f,df = np.cos(s),-np.sin(s)
        if eta:
            f += label*eta*np.cos(2*s)
            df -= 2*label*eta*np.sin(2*s)
    else:
        f,df = chi*label*np.sin(s),chi*label*np.cos(s)
    return (label*(dp*q/.5-p*dq/.6)*(1+label*proj+.5*parity*f)
            +p*q*.5*parity*df)


def incoming(axis,chi,times,rule,eta):
    nodes,weights = rule
    xi = x if axis==1 else y
    diffs = np.zeros((2,len(times)))
    for i,proj in enumerate(h):
        for side in (-1,1):
            # Source at xi+side*(T-t), with material shift -proj*t.
            start = xi+side*times
            slope = -side-proj
            knots = np.array([-14.,-13.4,-5.,-4.5,4.5,5.,13.4,14.])
            cuts = np.clip((knots[:,None]-start)/slope,0,times)
            cuts = np.sort(np.vstack((np.zeros_like(times),cuts,times)),axis=0)
            q,l = np.nonzero(np.diff(cuts,axis=0)>0)
            length = cuts[q+1,l]-cuts[q,l]
            tt = cuts[q,l,None]+.5*length[:,None]*(1+nodes)
            s = start[l,None]+slope*tt
            src = -g*proj*derivative(s,axis,chi,proj,(-1.)**i,eta)
            val = .25*length*(src@weights)
            res = np.bincount(l,weights=val,minlength=len(times))
            diffs[0] += res
            diffs[1] += side*res
    return diffs


def observation(order,nt,chi,eta=0.):
    times = 6+2*np.pi*np.arange(nt)/nt
    rule = leggauss(order)
    t1,X = incoming(1,chi,times,rule,eta)
    t2,Y = incoming(2,chi,times,rule,eta)
    D = t1+t2
    target = K*np.array([-np.sin(x)*np.sin(times)+chi*np.sin(y)*np.cos(times),
                         np.cos(x)*np.cos(times),chi*np.cos(y)*np.sin(times)])
    if eta:
        target[0] += K*eta*np.cos(2*x)*np.cos(2*times)
        target[1] -= K*eta*np.sin(2*x)*np.sin(2*times)
    flux = -np.mean(D*np.array([X,Y]),axis=1)
    predicted = .5*chi*K*K*np.array([-np.cos(x)*np.sin(y),np.sin(x)*np.cos(y)])
    return dict(order=order,nt=nt,chi=chi,error=np.max(abs(np.array([D,X,Y])-target)),
                fx=flux[0],fy=flux[1],residual=np.max(abs(flux-predicted)),
                sample=[D[0],X[0],Y[0]])


def winding(n,chi):
    theta = 2*np.pi*np.arange(n)/n
    t = 6+theta
    r = .5*np.exp(1j*theta)
    phi = K*(np.outer(np.sin(r.real),np.cos(t))+chi*np.outer(np.sin(r.imag),np.sin(t)))
    Z = 2*phi @ np.exp(1j*t)/n
    return dict(n=n,chi=chi,turn=np.angle(np.roll(Z,-1)*Z.conj()).sum()/(2*np.pi),
                gap=min(abs(Z)))


def orbit(n):
    def rhs(t,U):
        c,s = np.cos(t),np.sin(t)
        return -2*np.outer([c,s],np.array([-s,c])@U)
    step = 2*np.pi/n
    U = np.eye(2)
    for i in range(n):
        t = 6+i*step
        p = rhs(t,U)
        q = rhs(t+.5*step,U+.5*step*p)
        v = rhs(t+.5*step,U+.5*step*q)
        w = rhs(t+step,U+step*v)
        U += step*(p+2*q+2*v+w)/6
    vals = np.sort(np.linalg.eigvals(U))
    need(np.isrealobj(vals),'real multipliers')
    err = abs(vals/np.exp([-2*np.pi,2*np.pi])-1)
    return dict(n=n,small=vals[0],large=vals[1],err1=err[0],err2=err[1])


def original():
    return dict(K=K,gap=4.5-speed*(6+2*np.pi)-1,coverage=[R-(7+2*np.pi) for R in (20,24)],
                jets=[jet(delta,a) for delta in (.1,.05,.025,-.025)]+[jet(.025,0.)],
                moments=[moments(c) for c in (-1,0,1)],
                flux=[observation(n,t,c) for n,t in ((64,32),(96,64)) for c in (-1,0,1)],
                turns=[winding(n,c) for n in (64,128) for c in (-1,1)],
                orbit=[orbit(n) for n in (256,512)])


def shooting(n,eta):
    step = 2*np.pi/n

    def rhs(t,z):
        x0,y0 = z.real,z.imag
        c,s = np.cos(t),np.sin(t)
        dt = -np.sin(x0)*s+np.sin(y0)*c+eta*np.cos(2*x0)*np.cos(2*t)
        grad = np.cos(x0)*c-eta*np.sin(2*x0)*np.sin(2*t)+1j*np.cos(y0)*s
        return -2*dt*grad/(dt**2+abs(grad)**2)

    def integrate(initial):
        z = initial
        path = [z]
        for j0 in range(n):
            t = 6+step*j0
            k1 = rhs(t,z)
            k2 = rhs(t+step/2,z+step*k1/2)
            k3 = rhs(t+step/2,z+step*k2/2)
            k4 = rhs(t+step,z+step*k3)
            z = z+step*(k1+2*k2+2*k3+k4)/6
            path.append(z)
        return np.array(path)

    times = 6+step*np.arange(n+1)
    approx = eta*np.exp(1j*times)*(-.8*np.sin(2*times)-.4j*np.cos(2*times))
    z = approx[0]
    for count in range(7):
        path = integrate(z+1.e-7*np.array([0.,1.,-1.,1j,-1j]))
        last = path[-1]
        cols = (last[[1,3]]-last[[2,4]])/2.e-7
        mat = np.vstack((cols.real,cols.imag))
        diff = last[0]-z
        if abs(diff)<1.e-12 or count==6:
            break
        dz = np.linalg.solve(mat-np.eye(2),[diff.real,diff.imag])
        z -= dz[0]+1j*dz[1]
    loop = path[:,0]
    sv = sorted(abs(np.linalg.eigvals(mat)))
    return dict(n=n,eta=eta,x=z.real,y=z.imag,iterations=count,closure=abs(diff),
                rmin=min(abs(loop)),rmax=max(abs(loop)),
                turn=np.angle(loop[1:]*loop[:-1].conj()).sum()/(2*np.pi),
                small=sv[0],large=sv[1],asymp=max(abs(loop-approx))/eta,
                samples=[[v.real,v.imag] for v in loop[::n//32]])


def compute():
    d = original()
    d['extra'] = observation(96,64,1,.02)
    d['shooting'] = [shooting(n,eta) for n in (256,512) for eta in (.02,.01)]
    return d


def audit(d):
    step,der = smooth(np.array([0.,.5,1.]))
    need(np.array_equal(step,[0.,.5,1.]) and der[1]>0,'cutoff')
    jets = d['jets']
    need(all(r['check']<1e-12 and r['inverse']<1e-12 and r['D']>.3 for r in jets),'jets')
    need(jets[2]['err']<min(.001,.5*jets[1]['err']) and jets[-1]['acc']==0,'rotor')
    need(abs(jets[2]['acc']-jets[3]['acc'])<1e-12,'reflection')
    mom = d['moments']
    spread = max(np.max(np.ptp([r[k] for r in mom],axis=0)) for k in ('total','first','second'))
    need(spread<1e-13 and abs(mom[0]['third']-mom[-1]['third'])>1e-3,'moments')
    need(min(d['coverage'])>0 and d['gap']>0 and min(z['minimum'] for z in mom)>0,'room')
    flux = d['flux']
    need([(r['order'],r['chi']) for r in flux]==[(n,c) for n in (64,96) for c in (-1,0,1)],'set')
    change = max(abs(r[k]-s[k]) for r,s in zip(flux[:3],flux[3:]) for k in ('fx','fy'))
    need(change<1e-9,'flux refinement')
    for r in flux[3:]+[d['extra']]:
        need(r['error']<1e-8 and r['residual']<1e-9,'retarded integral')
        for k in ('fx','fy'):
            need(r['chi']*r[k]>0 if r['chi'] else abs(r[k])<1e-9,'direction')
    need(all(abs(r['turn']-r['chi'])<1e-12 and r['gap']>0 for r in d['turns']),'winding')
    for k in ('err1','err2'):
        need(d['orbit'][1][k]<min(1e-6,d['orbit'][0][k]),'monodromy')
    loops = d['shooting']
    need([(r['n'],r['eta']) for r in loops]==[(n,f) for n in (256,512) for f in (.02,.01)],'paths')
    for r in loops:
        need(r['closure']<1e-9 and .3*r['eta']<r['rmin']<r['rmax']<r['eta'],'return')
        need(abs(r['turn']+1)<1e-7 and r['small']<.1 and r['large']>10,'type')
    for j0 in (0,2):
        need(loops[j0+1]['asymp']<.5*loops[j0]['asymp'],'asymptotics')
    dif = max(np.hypot(s['x']-r['x'],s['y']-r['y']) for r,s in zip(loops[:2],loops[2:]))
    need(dif<1e-7,'orbit refinement')
    return dict(moment_spread=spread,flux_change=change,path_change=dif,initial_flux='REJECTED',
                corrected='PASS',scope='jet and limiting equations, not finite full 3D ensemble')


def mutations(d):
    for group,key,value in [('jets','D',0.),('moments','total',0.),('flux','error',.1),
                            ('flux','fx',-1.),('turns','turn',0.),('orbit','err2',.1),
                            ('shooting','turn',1.),('shooting','closure',.1)]:
        bad = deepcopy(d)
        bad[group][-1][key] = value
        yield bad
