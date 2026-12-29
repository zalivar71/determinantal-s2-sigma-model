from copy import deepcopy
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_bvp, simpson

a = .6
b = np.sqrt(1-a*a)
eta = np.diag([-1.,1.,1.,1.])
radii = (6,12,24,48,96,192)
lengths = (12,18,24)
meshes = (512,1024,2048)


def require(ok, label):
    if not ok:
        raise ValueError(label)


def norm(x):
    return float(np.max(np.abs(x)))


def jet(F):
    g = eta+F.T @ F
    d = np.sqrt(-np.linalg.det(g))
    mech = -d*np.linalg.inv(g)
    return g, d, mech, -F @ mech


def tests():
    rng = np.random.default_rng(650)
    errors = []
    for _ in range(96):
        tang = rng.uniform(-.3,.3,(2,3))
        p = rng.uniform(-2,2,2)
        g,d,H,flux = jet(np.column_stack((tang,p)))
        M = np.eye(2)+tang @ eta[:3,:3]@tang.T
        L = flux[:,3]
        rec = M @ L/np.sqrt(-np.linalg.det(g[:3,:3])-L @ M @ L)
        errors.append(max(norm(rec-p),norm(g+np.sqrt(-np.linalg.det(H))*np.linalg.inv(H))))
    faces = []
    for u in (0.,-.7,.7,-.95,.95):
        P = np.array([.9,-.4])
        A = np.array([[0.,-1.],[1.,0.]])
        cov = np.array([-u,0.,0.,1.])

        def pole(theta):
            F = np.outer((np.cos(theta)*np.eye(2)+np.sin(theta)*A)@P,cov)
            g,d,H,flux = jet(F)
            return H, -A @ flux @ cov

        H,I = pole(0.)
        d = np.sqrt(1+(1-u*u)*(P @ P))
        tau = b-1/d
        relative = H @ cov+np.array([u*b,0.,0.,b])
        size = np.linalg.norm(I)
        omega = -1.3
        clock = np.linalg.norm(omega*pole(np.pi/2)[1]-a*A @ I)
        err = max(norm(relative-[u*tau,0.,0.,tau]),norm(I+(1-u*u)*A @ P/d),
                  abs(size**2/(1-u*u)+(b-tau)**2-1),abs(clock-abs(omega-a)*size))
        jumps = []
        for delta in (0.,1.1):
            HH,II = pole(delta)
            jump = float(np.linalg.norm(II-I))
            err = max(err,norm(HH-H),abs(jump-2*np.sin(delta/2)*size))
            jumps.append(jump)
        faces.append(dict(u=u,tau=tau,I=size,clock=clock,err=err,zero=jumps[0],jump=jumps[1]))
    vals = []
    for s in np.linspace(0,5,21):
        K = .7*np.array([-np.sin(.8*s),np.cos(.8*s),0.])
        F = np.outer(.8*K,[1.,-1.,0.,0.])
        g,d,H,flux = jet(F)
        vals.append(dict(err=max(norm(H+eta-np.outer([1,1,0,0],[1,1,0,0])*(.7*.8)**2),
                                 abs(d-1),norm(F[:,1]+F[:,0]),norm(flux @ np.array([1,-1,0,0]))),
                         Z=np.linalg.norm(F[:,0]-a*K)))
    return dict(inverse=errors,faces=faces,null=vals)


def radial(R,L):
    k = a/b

    def ode(x,y):
        f,p = y
        return np.array([p,(1+p*p)*(-a*a*np.sin(f)*np.cos(f)/(1-a*a*np.sin(f)**2)-2*p/(R+x))])

    def bc(left,right):
        return np.array([left[0],right[1]-(k+1/(R+L))*(np.pi/2-right[0])])

    x = np.linspace(0,L,161)
    start = np.array([np.pi/2-2*np.arctan(np.exp(-k*x)),k/np.cosh(k*x)])
    sol = solve_bvp(ode,bc,x,start,tol=1.e-9,max_nodes=5000)
    grid = []
    for n in meshes:
        x = np.linspace(0,L,n+1)
        f,p = sol.sol(x)
        t = 1+x/R
        C = np.sqrt(b*b+(a*np.cos(f))**2)
        ell = C/np.sqrt(1+p*p)
        w = C*np.sqrt(1+p*p)-b
        A = simpson(t*t*w,x=x)
        B = simpson(2*t*w,x=x)
        D = simpson(t*t*(3*w-ell*p*p),x=x)
        grid.append(dict(n=n,A=A,B=B,D=D))
    P = R*(b-ell[0])
    area = 4*np.pi*R*R
    return dict(R=R,L=L,status=sol.status,nodes=len(sol.x),rms=norm(sol.rms_residuals),
                fmin=f.min(),fmax=f.max(),pmin=p.min(),p0=p[0],ell=ell[0],ellL=ell[-1],
                bc=norm(bc(sol.y[:,0],sol.y[:,-1])),grid=grid,A=A,P=P,I=np.sqrt(1-ell[0]**2),
                W=area*A,virial=area*P,ratio=P/A)


def compute():
    return dict(tests=tests(),profiles=[radial(r,l) for r in radii for l in lengths])


def audit(data):
    q = data['tests']
    err = max(max(q['inverse']),max(i['err'] for i in q['faces']+q['null']))
    require(len(q['inverse'])==96 and len(q['faces'])==5 and len(q['null'])==21 and err<2e-11,'jet')
    require(all(i['jump']>.05 and i['zero']<2e-11 for i in q['faces']),'jump')
    require(min(i['Z'] for i in q['null'])>.1,'null')
    rows = data['profiles']
    require([(r['R'],r['L']) for r in rows]==[(R,L) for R in radii for L in lengths],'sample')
    results = []
    for j,r in enumerate(rows):
        R,L = r['R'],r['L']
        require(r['status']==0 and r['nodes']<=5000 and r['rms']<=2e-9 and r['bc']<=2e-9,'ode')
        require(min(r['fmin'],np.pi/2-r['fmax'],r['pmin'])>=-1.e-9 and 0<r['ell']<b,'branch')
        require(r['P']>2*a and abs(r['P']-R*(b-r['ell']))<2e-11,'pressure')
        t = 1+L/R
        g = r['grid']
        require(tuple(i['n'] for i in g)==meshes,'mesh')
        diffs = [max(abs(z[k]-y[k]) for k in ('A','B','D')) for y,z in zip(g,g[1:])]
        require(diffs[-1]<2e-6,'grid')
        e1 = abs(r['P']-g[-1]['B']-R*t*t*(b-r['ellL']))
        e2 = abs(r['P']-g[-1]['D']-R*t**3*(b-r['ellL']))
        require(max(e1,e2)<2e-6,'edge')
        change = 0. if L==lengths[0] else max(abs(r[k]-rows[j-1][k]) for k in ('A','P','I'))
        if L==lengths[-1]:
            require(change<1e-5 and r['A']>=a-1e-6,'cutoff')
        results.append(dict(R=R,L=L,coarse=diffs[0],fine=diffs[1],edge1=e1,edge2=e2,change=change))
    r = rows[-1]
    ratios = [r['A']/a,r['P']/(2*a),r['I']/a,r['P']/(2*r['A'])]
    require(max(abs(x-1) for x in ratios)<.05,'limit')
    return dict(err=err,rows=results,ratios=ratios)


def mutations(data):
    for path in [('tests','inverse',0),('tests','faces',0,'jump'),('profiles',0,'P'),
                 ('profiles',-1,'ellL'),('tests','null',0,'Z')]:
        case = deepcopy(data)
        obj = case
        for key in path[:-1]:
            obj = obj[key]
        obj[path[-1]] = 1. if path[-1]==0 or path[-1]=='ellL' else 0.
        yield case
