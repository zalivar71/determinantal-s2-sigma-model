"""Small experiments and independent FP64 cross-checks of selected volume runs."""
import json, math, runpy, sys, struct, zlib
from pathlib import Path
import numpy as np
import lines, twins, meridian
from lines import need

ROOT=Path(__file__).resolve().parents[1]
FLIGHT=ROOT/'BLIND/survival/flight'
evolve=runpy.run_path(str(FLIGHT/'evolve.py'))
op=evolve['L2']
octants=op.get_octants('tplus')

def read(path):
    return json.loads(path.read_text())

def save(path,data):
    temp=path.with_suffix('.tmp')
    temp.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    temp.replace(path)

def picture(path,w):
    """Fixed camera. Log projection of nonnegative excess along z."""
    a=np.log1p(30*np.maximum(w.T[::-1],0)/max(float(w.max()),1.e-14))/np.log(31)
    knots=np.array([[4,9,24],[21,47,130],[24,171,226],[165,104,255],[255,241,185]])
    rgb=np.stack([np.interp(a,np.linspace(0,1,5),k) for k in knots.T],axis=-1).astype('uint8')
    rgb=rgb.repeat(max(1,480//len(rgb)),0).repeat(max(1,480//len(rgb)),1)
    def block(tag,data):
        return struct.pack('>I',len(data))+tag+data+struct.pack('>I',zlib.crc32(tag+data))
    buf=b''.join(b'\0'+row.tobytes() for row in rgb)
    path.write_bytes(b'\x89PNG\r\n\x1a\n'+block(b'IHDR',struct.pack('>IIBBBBB',rgb.shape[1],rgb.shape[0],8,2,0,0,0))
                     +block(b'IDAT',zlib.compress(buf))+block(b'IEND',b''))

def topology(N,h):
    views=[]
    for flip in ((0,0,0),(1,0,0)):
        try:
            try:loops,_=lines.curves(N,(0.,0.),flip,scan=True)
            except ValueError:loops,_=lines.closed(N,flip)
            # Absolute lengths are reported separately for each triangulation.
            signs=[int(s) for s,p in loops]
            links=sorted(lines.lk(p,q) for i,(s,p) in enumerate(loops) for t,q in loops[i+1:] if s!=t)
            views.append(dict(signs=sorted(signs),links=links,
                lengths=[float(h*np.linalg.norm(np.roll(p,1,axis=0)-p,axis=1).sum()) for s,p in loops]))
        except ValueError as exc:
            return dict(status='OPEN',reason=str(exc),views=views)
    ok=all(views[0][k]==views[1][k] for k in ['links','signs'])
    return dict(status='agree' if ok else 'OPEN',views=views)

def profile():
    return {k:np.asarray(v) for k,v in read(FLIGHT/'start.json').items()}

def rotating(N):
    return np.stack((-N[1],N[0],np.zeros_like(N[0])))

def seed(kind,n,h):
    if kind=='ring':
        cfg=dict(read(FLIGHT/'cases.json')['CORE96_CTRL_96'],Nx=n,Ny=n,Nz=n,h=h,r_tap_in=7.,r_tap_out=9.5)
        N,V,_=evolve['build_sr_ic_np'](cfg,profile())
        return N,V
    if kind=='collision-o4':
        big=n>=240
        d,arm,start,cut,face,end=(9.,15.,9.,14.,4.75,8.) if big else (7.5,8.,4.,7.4,3.75,6.75)
        c=dict(map=profile(),start=start,cut=cut,face=face,end=end,s=12/37)
        N=np.zeros((3,n,n,n));N[0]=1.
        V=.6*rotating(N)
        for side in (-1,1):
            coords=(np.arange(n)-n//2)*h
            idx=[np.flatnonzero(abs(coords-shift)<cut+.001) for shift in (side*d,arm,0.)]
            i,j,k=np.meshgrid(*idx,indexing='ij')
            X,Y,Z=coords[i]-side*d,coords[j]-arm,coords[k]
            use=(X*X+Y*Y+Z*Z<(cut+.001)**2)&(-side*X<end+.001)
            i,j,k,X,Y,Z=[a[use] for a in (i,j,k,X,Y,Z)]
            y,z=(21*Y+20*Z)/29,(21*Z-20*Y)/29
            u=-side*c['s']*X+35/37*z
            r=np.hypot(35/37*X+side*c['s']*z,y)
            value=lambda t:meridian.piece(c,r,u,-side*X,t)
            f=value(0.)
            eps=1.e-5
            v=.6*rotating(f.T).T+.56*(value(eps)-value(-eps))/(2*eps)
            v-=f*(f*v).sum(-1,keepdims=True)
            for sign in (-1,1):
                N[:,sign*i%n,sign*j%n,k]=f.T
                V[:,sign*i%n,sign*j%n,k]=v.T
        return N,V
    x,y,z=np.meshgrid(*[(np.arange(n)-n//2+s)*h for s in (.13,.21,.37)],indexing='ij')
    r2=x*x+y*y+z*z
    v=.19*n*h*np.maximum(0.,1.-r2/(.46*n*h)**2)**1.25
    den=r2+v*v
    p,q,r,s=2*v*x/den,2*v*y/den,2*v*z/den,(r2-v*v)/den
    if kind=='linked-pair':
        N=np.stack((s*s+r*r-p*p-q*q,2*(p*r+q*s),2*(q*r-p*s)))
    else:
        f=(p+1j*q)**2+(s+1j*r)**3
        N=np.stack((2*f.real,2*f.imag,1-abs(f)**2))/(1+abs(f)**2)
    return N,None

def invert(xp,N,V,h):
    P=xp.empty_like(N)
    worst=0.
    # Each retained plane needs only nearest neighbours for this local inversion.
    for i in range(0,N.shape[1],8):
        j=min(i+8,N.shape[1])
        ids=xp.arange(i-1,j+1)%N.shape[1]
        z,v=N[:,ids],V[:,ids]
        # Halo velocities are unused. Residual there is not part of this test.
        v[:,0]=0.;v[:,-1]=0.
        p,res=op.vel_to_pi_logs2_newton(xp,z,v,1/h,octants,n_iter=24)
        need(math.isfinite(float(res)) and float(res)<1.e-8,'velocity inversion')
        worst=max(worst,float(res))
        P[:,i:j]=p[:,1:-1]
    return P,worst

def wave(xp,out):
    tests=[]
    for n in (16,32):
        h=2*math.pi/n
        def exact(t):
            x=xp.arange(n)[:,None,None]*h-t+xp.zeros((1,3,3))
            f=.23*xp.sin(x)
            N=xp.stack((xp.cos(f),xp.sin(f),0*f))
            return N,-.23*xp.cos(x)*rotating(N)
        N,P=exact(0.)
        low=math.inf
        for i in range(9):
            H,D=op.hamiltonian_density_logs2(xp,N,P,1/h,octants)
            if not i:w0=float((H-1).sum())
            low=min(low,float(D.min()))
            need(float(D.min())>.05 and abs(float((H-1).sum())/w0-1)<.005,'wave guard')
            if i<8:N,P,_=op.rk4_step_logs2_xp(xp,N,P,.005,1/h,'tplus')
        err=max(float(abs(f-y).max()) for f,y in zip((N,P),exact(.04)))
        tests.append(dict(n=n,max_error=err,D_min=low))
        np.savez(out/f'wave-{n}.npz',N=xp.asnumpy(N) if xp!=np else N,Pi=xp.asnumpy(P) if xp!=np else P)
    ratio=tests[0]['max_error']/tests[1]['max_error']
    save(out/'result.json',dict(mode='fresh null wave',t=.04,backend=xp.__name__,meshes=tests,ratio=ratio))
    need(3.5<ratio<4.5,'wave convergence')
    print('PASS analytic null wave',tests,'error ratio',ratio)

def comparison(meta):
    old=read(ROOT/'diversity/matched.json')['prep'][str(meta['n'])]
    result=dict(field_sha=old['initial_map']==meta['initial_map'],changed_cells=old['differing_cells']==meta['differing_cells'])
    for tag in twins.TWINS:
        a,b=meta['inputs'][tag],old['inputs'][tag]
        result[tag+'_sha']=a['pi_sha']==b['pi_sha']
        result[tag+'_rate_error']=abs(a['rate']-b['rate'])
    return result

def run(args,out):
    kind=args.case
    xp,gpu=evolve['get_mod'](args.backend)
    cpu=xp.asnumpy if gpu else np.asarray
    if kind=='wave':return wave(xp,out)
    lines.controls()
    full=args.scale=='reference'
    meta={}
    if kind=='matched':
        n=(240 if args.fine else 200) if full else 60
        h=(48 if full else 30)/n
        stride=(24 if args.fine else 20) if full else 1
        dt=.432/stride if full else .01
        steps=(7 if args.branch=='down' else 8)*stride if full else 2
        N,P,meta=twins.prepare(n,None if args.prepare_only else args.branch,h*n)
        if full:meta['comparison']=comparison(meta)
        save(out/'preparation.json',meta)
        need(meta['admitted'],'initial guard')
        if full:
            c=meta['comparison']
            need(c['changed_cells'] and max(c[k+'_rate_error'] for k in twins.TWINS)<1e-8,'preparation mismatch')
            print('match diagnostics',c)
        if args.prepare_only:
            print('PREPARATION ONLY',meta['inputs'])
            return
        N,P=xp.asarray(N),xp.asarray(P)
    else:
        n,h=dict(ring=(40,.5),trefoil=(56,.4),**{'linked-pair':(40,.5),'collision-o4':(64,.5)})[kind]
        dt,stride,steps=.01,1,2
        if full:
            n=288 if args.fine else 240
            h=96/n
            stride=12 if args.fine else 10
            dt=.64/stride
            steps=61*stride
        N,V=seed(kind,n,h)
        N=xp.asarray(N)
        if V is not None:
            P,meta['inversion_residual']=invert(xp,N,xp.asarray(V),h)
            del V
        else:P=.75*rotating(N)
    if args.prepare_only:steps=0
    rows=[]
    report=dict(case=kind,scale=args.scale,backend=args.backend,n=n,h=h,dt=dt,steps=steps,
                branch=args.branch if kind=='matched' else None,initial=meta,rows=rows)
    defect=0.
    for i in range(steps+1):
        H,D=op.hamiltonian_density_logs2(xp,N,P,1/h,octants)
        q=N[0]*P[1]-N[1]*P[0]
        w=H-.6*q-.8
        W=float(w.sum())*h**3
        if i==0:w0=W
        theta=max(float(xp.arccos(xp.clip(xp.sum(N*xp.roll(N,1,j),axis=0).min(),-1,1))) for j in (1,2,3))*180/math.pi
        unit=float(abs(xp.sum(N*N,axis=0)-1).max())
        tan=float(abs(xp.sum(N*P,axis=0)).max())
        row=dict(step=i,t=i*dt,W=W,Q3=float((q-.75).sum())*h**3,D=float(D.min()),angle=theta,
                 norm=unit,tangent=tan,projection_defect=float(defect),drift=abs(W/w0-1))
        ok=all(math.isfinite(v) for v in row.values()) and theta<=45 and row['D']>=.05 and max(unit,tan)<2e-5 and row['drift']<=.005
        row['admitted']=ok
        rows.append(row)
        if i%stride==0 or not ok:
            if ok:row['polar']=topology(cpu(N),h)
            if ok and (not full or args.save_fields) and i in (0,steps):
                np.savez(out/f'state-{i}.npz',N=cpu(N),Pi=cpu(P))
            picture(out/f'projection-{i}.png',cpu(w.sum(2))*h)
            if full and ok:
                if kind=='matched':
                    old=read(ROOT/'diversity/matched.json')['runs'][f'{n}-{args.branch}'][i//stride]
                    links=sorted(k[-1] for k in old['views'][0]['links']) if old.get('views') else None
                    expected=len(old['views'][0]['sign']) if old.get('views') else None
                else:
                    old=read(ROOT/f'encounters/O4-{n}.json')['rows'][i//stride]
                    links=None
                    expected=len(old['lines'])
                need(abs(old['t']-i*dt)<1e-6,'sample time')
                topo=row['polar']
                row['reference']=dict(dW=W-old['total'][0],dQ=row['Q3']-old['total'][4],
                    dD=row['D']-old['D'],dAngle=theta-old['angle'],count=expected,links=links,
                    count_equal=topo['status']=='agree' and len(topo['views'][0]['signs'])==expected,
                    links_equal=None if links is None else topo['status']=='agree' and topo['views'][0]['links']==links)
            save(out/'result.json',report)
        if not ok:raise ValueError(f'guard at step {i}')
        if i<steps:
            del H,D,q,w
            N,P,defect=op.rk4_step_logs2_xp(xp,N,P,dt,1/h,'tplus')
    print('ADMITTED',kind,'last step',steps,'W',W,'polar',rows[-1]['polar'],'see result.json for comparisons')

def verify_small(dest):
    """Apply the same tests to a new run or to an earlier saved small run."""
    data=read(dest/'result.json')
    ref=read(Path(__file__).with_name('small.json'))
    if data.get('mode')=='fresh null wave':
        need([r['n'] for r in data['meshes']]==[16,32] and data['t']==.04,'wave inputs')
        for d,r in zip(data['meshes'],ref['wave']['meshes']):
            need(abs(d['max_error']-r['max_error'])<1e-10,'wave error')
        return
    case=data['case']
    need(data['scale']=='small' and data['steps']==2 and len(data['rows'])==3,'short scope')
    if case=='matched' and data['branch']=='down':
        case='down'
    old=ref[case]
    need(all(data[k]==old[k] for k in ('n','h','dt','branch')),'configuration')
    for r,s in zip(data['rows'],old['rows']):
        need(r['step']==s['step'] and r['t']==s['t'] and r['admitted'],'samples')
        for key in ('W','Q3','D','angle'):
            need(math.isclose(r[key],s[key],abs_tol=1e-7,rel_tol=1e-8),key)
        need(r['polar']['status']=='agree' and len(r['polar']['views'])==2,'unresolved sample')
        for view,prev in zip(r['polar']['views'],s['polar']['views']):
            need(view['signs']==prev['signs'] and view['links']==prev['links'],'polar signature')
        if r['step'] in (0,2):
            with np.load(dest/f"state-{r['step']}.npz",allow_pickle=False) as fields:
                N,P=fields['N'],fields['Pi']
                need(N.shape==P.shape==(3,)+(data['n'],)*3 and N.dtype==P.dtype==np.float64,'FP64 arrays')
                H,D=op.hamiltonian_density_logs2(np,N,P,1/data['h'],octants)
                q=N[0]*P[1]-N[1]*P[0]
                need(abs(float((H-.6*q-.8).sum()*data['h']**3)-s['W'])<1.e-6,'field work')
                need(abs(float((q-.75).sum()*data['h']**3)-s['Q3'])<1.e-6,'field excess')
                need(abs(float(D.min())-s['D'])<1e-7,'field determinant')
    print('PASS short run and saved endpoint integrals',case)
