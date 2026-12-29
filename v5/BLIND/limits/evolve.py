"""Optional fresh evolution. Use one process and a C++17 compiler."""
import ctypes as ct,sys,numpy as np,math,json,subprocess,tempfile,hashlib,runpy
from pathlib import Path
from itertools import product
from types import SimpleNamespace
DIR=Path(__file__).resolve().parent
ref=SimpleNamespace(**runpy.run_path(str(DIR/'inverse.py')))
octs=ref.get_octants('tplus')
def cases():return json.loads((DIR/'launch.json').read_text())
def need(v,s):
    if not v:raise ValueError(s)
def native(td,h,dt):
    # Keep every floating operation in the stepping kernel. Record per-stage
    # lower bounds on D and on neighbouring scalar products, including seams.
    path=DIR/'step.cpp'
    src=path.read_text()
    need(src.count('double w=.25/')==1 and src.count('if(same){')==1,'hooks')
    src='static double dmin3=1.,dot3=1.;\n'+src
    src=src.replace('if(same){','if(same){ dmin3=std::min(dmin3,1./(1.+pp));')
    src=src.replace('v=v+(p+x*px', '''double cc=1.+X+Y+Z+(X*Y-A*A)+(X*Z-B*B)+(Y*Z-C*C);
        dmin3=std::min(dmin3,16.*cc*cc*w*w);
        dot3=std::min(dot3,std::min({g[a].c,g[b].c,g[c].c}));
        v=v+(p+x*px''')
    src+='''
extern "C" void watch(double *result){
 result[0]=dmin3; result[1]=dot3; dmin3=1.;dot3=1.;
}
'''
    p=Path(td)/'test.cpp';p.write_text(src)
    out=Path(td)/'solver.so'
    subprocess.run(['c++','-std=c++17','-O3','-march=native','-fPIC','-shared',str(p),'-o',str(out)],check=True)
    lib=ct.CDLL(str(out))
    f=lib.advance67; f.argtypes=[ct.c_void_p,ct.c_int,ct.c_double,ct.c_double,ct.c_int]; f.restype=ct.c_double
    g=lib.watch; g.argtypes=[ct.c_void_p]; g.restype=None
    def step(y,k):
        need(y.flags.c_contiguous and y.dtype==np.float64 and y.shape==(len(y),)*3+(6,),'abi')
        err=f(y.ctypes.data,len(y),h,dt,k)
        d=np.zeros(2);g(d.ctypes.data)
        need(err>=0. and np.isfinite(y).all(),'finite')
        return dict(proj=err,D=float(d[0]),angle=math.degrees(math.acos(np.clip(d[1],-1.,1.))))
    return step
def launch(c,n,round_axis=0.):
    need(c['family']=='two_wave' and c['phase_kind']=='bip' and c.get('A_p2',0)==c['A_u']==c['m_u']==0 and c['lr_phase_parity']==1.,'family')
    h=c['L']/n
    x=(np.arange(n)-n/2)*h
    X,Y,Z=x[:,None,None],x[None,:,None],x[None,None,:]
    rr=X*X+Y*Y
    # Extra rounded-axis control has exactly the same pulse outside rho<r0.
    rad=np.sqrt(rr)
    if round_axis:
        u=(rad/round_axis)**2
        # Same radius and two derivatives at join. Even at the axis.
        rad=np.where(u<1,round_axis*(3./8+.75*u-.125*u*u),rad)
    outer=np.clip((np.sqrt(rr+Z**2)-.4*c['L'])/(.08*c['L']),0,1)
    cut=1-outer**3*(10+outer*(-15+6*outer))
    dr=rad-c['R0']
    env=.5*(1-np.tanh(dr/(c['rad_width_fac']*c['w_r'])))
    rr_u=np.exp(-.5*(dr/c['w_r'])**2)
    def signal(t):
        theta=azimuth=0.
        for sign in ([1] if c.get('single_wave') else [1,-1]):
            zeta=sign*Z+c['z0']-c['v_z']*t
            s=zeta/c['w_z']
            theta=theta+c['A_p']*env*s*np.exp(.5*(1-s*s))
            t0=zeta+c['dz_rel']
            azimuth=azimuth+c['A_u0']*rr_u*np.exp(-.5*(t0/c['w_z'])**2)*np.cos(.35*c['k_z']*t0-.5*c['om_kg']*t)
        return np.stack((theta,azimuth))
    phase,u=signal(0.)*cut
    k=1.e-6
    omega,dotu=(signal(k)-signal(-k))*(cut/(2*k))
    omega+=c['a']
    need(abs(u).max()<.95,'initial latitude limiter')
    complex_xy=np.sqrt(1.-u*u)*np.exp(1j*phase)
    change=complex_xy*(1j*omega-u*dotu/(1.-u*u))
    N=np.stack((complex_xy.real,complex_xy.imag,u))
    N/=np.linalg.norm(N,axis=0)
    V=np.stack((change.real,change.imag,dotu))
    V-=N*np.sum(V*N,axis=0)
    speed=np.linalg.norm(V,axis=0)
    cap=c.get('v_cap',.9)
    V/=np.maximum(1.,speed/cap)
    V-=N*np.sum(V*N,axis=0)
    P,e=ref.vel_to_pi_logs2_newton(np,N,V,1/h,octs,n_iter=20)
    need(e<1.e-11,'inversion')
    H,_=ref.hamiltonian_density_logs2(np,N,P,1/h,octs)
    W=float((H-c['a']*(N[0]*P[1]-N[1]*P[0])-np.sqrt(1-c['a']**2)).sum()*h**3)
    info={'raw_speed':float(speed.max()),'limited':int((speed>cap).sum()),'eps':round_axis,'W':W}
    return np.ascontiguousarray(np.moveaxis(np.concatenate([N,P]),0,-1)),info

def counts(y,h,tau=.77):
    w=y[...,2]
    n=len(w)
    r=(np.arange(n)-n//2)*h
    x,s,z=r[:,None,None],r[None,:,None],r[None,None,:]
    rho=np.hypot(x,s)
    def diff(j):
        a=y[...,:3]
        return (8*(np.roll(a,-1,j)-np.roll(a,1,j))+np.roll(a,2,j)-np.roll(a,-2,j))/(12*h)
    d=np.sum(y[...,:3]*np.cross(x[...,None]*diff(0)+s[...,None]*diff(1),diff(2)),axis=3)
    u=np.clip((abs(w)-tau)/(1-tau),0.,1.)
    g=30*(u*(1-u))**2/(1-tau)
    total=(h**3/(2*np.pi)**2)*d*g*(rho>=1.2*h)/(rho**2+1.e-28)
    return dict(nu=[float(total[:,:,:n//2].sum()),float(total[:,:,n//2+1:].sum())],axis=float(abs(w[n//2,n//2]).max()),equator=float(abs(w[:,:,n//2]).max()),near=float(abs(w[(np.broadcast_to(rho,w.shape)<1.2*h)]).max()),bounds=[float(w.min()),float(w.max())])

def boundary(y,side,direction):
    n=len(y);m=n//2
    v=y[:,:,:,:2]
    plane=v[m: ,m] if direction==0 else v[m,m:]
    f=plane[:,:,0]+1j*plane[:,:,1]
    loop=f[:,:m+1] if side<0 else f[:,m:]
    a,b,c,d=loop[:-1,0],loop[-1,:-1],loop[:0:-1,-1],loop[0,:0:-1]
    u=np.r_[a,b,c,d]
    delta=np.angle(np.roll(u,-1)*u.conj())
    need(min(abs(u))>1.e-10 and max(abs(delta))<np.pi-1.e-8,'zero near edge')
    w=sum(delta)/(2*np.pi)
    need(abs(w-round(w))<1.e-9,'integer')
    return u,delta,round(w),np.repeat(np.arange(4),[len(a),len(b),len(c),len(d)])
def change(j,k):
    x,dx,w,s=j
    y,dy,v,_=k
    dt=np.angle(y*x.conj())
    need(np.max(abs(dt))<np.pi-1.e-9,'step ambiguity')
    c=(dt+dy-np.roll(dt,-1)-dx)/(2*np.pi)
    need(max(abs(c-np.rint(c)))<1.e-8 and int(sum(np.rint(c)))==v-w,'edge count')
    return [[int(s[p]),int(p),int(round(c[p]))] for p in np.nonzero(np.rint(c))[0]]
def run(tag,root):
    name,res,smooth,fast=tag.split('-')
    n=int(res)
    dt=(.075 if n==64 else (.06 if n==80 else .05))/float(fast)
    c=cases()[name]['cfg'].copy()
    h=c['L']/n
    y,ic=launch(c,n,float(smooth))
    print(tag,ic,flush=True)
    prev={};events=[];summary=[];seen=[];er=0.
    st=round(1.5/dt)
    md=1.;ma=0.;lo=0.
    end=12 if name.startswith('GENTLE') else 6
    folder=root/tag
    folder.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as td:
        step=native(td,h,dt)
        for k in range(round(end/dt)+1):
            t=round(dt*k,8)
            if k:
                q=step(y,1)
                need(q['D']>=.05 and q['angle']<45. and q['proj']<2.e-5,(k,q))
                md=min(md,q['D']);ma=max(ma,q['angle'])
            N=y[...,:3]
            lo=min(lo,float(N[...,2].min()))
            poles=[]
            for side,direct in product((-1,1),(0,1)):
                flag=(side,direct)
                current=boundary(y,side,direct)
                if k:
                    ds=change(prev[flag],current)
                    if ds:
                        events.append([t,side,direct,ds])
                        print(tag,events[-1],flush=True)
                prev[flag]=current
                poles.append(current[2])
            summary.append([t,*poles])
            if k%st==0:
                a=N.copy()

                H,D=ref.hamiltonian_density_logs2(np,*np.split(np.moveaxis(y,-1,0),2),1/h,octs)
                w=float((H-c['a']*(y[...,0]*y[...,4]-y[...,1]*y[...,3])-np.sqrt(1-c['a']**2)).sum()*h**3)
                ma=max(ma,max(float(np.degrees(np.arccos(np.clip(np.sum(N*np.roll(N,1,j),axis=3).min(),-1,1))))for j in range(3)))
                md=min(md,float(D.min()))
                need(md>=.05 and ma<45.,('at',t,md,ma))
                er=max(er,abs(w/ic['W']-1))
                u=counts(y,h)
                seen.append(dict(t=t,theta=ma,minD=md,dW=w/ic['W']-1,sha=hashlib.sha256(a.tobytes()).hexdigest(),**u))
    out=dict(tag=tag,N=n,L=c['L'],dt=dt,initial=ic,frames=seen,bad=None,events=events,states=summary,lower=lo,max_drift=er)

    return out
if __name__=='__main__':
    expected=json.loads((DIR/'crossings.json').read_text())
    for tag in sys.argv[1:] or ['GENTLE-64-0-1']:
        target=expected[tag]
        with tempfile.TemporaryDirectory() as root:
            data=run(tag,Path(root))
        need(data['states']==target['states'] and data['events']==target['events'],'edge chronology')
        need(data['max_drift']<1.e-5 and data['lower']>-.77 and data['initial']['limited']==0,'limits')
        need(math.isclose(data['initial']['W'],target['initial']['W'],rel_tol=1.e-9),'initial work')
        print('PASS fresh 3D',tag,len(data['states']),data['max_drift'])
