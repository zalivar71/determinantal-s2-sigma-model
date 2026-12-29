"""Free release of open-domain profiles in lab 3-vectors using ../axis/meridian.cpp.
No fixed parity in z. Only the initial velocity can be corrected for P, Q.
"""
from jr_cross import reach,getpoints,bell,np,HERE,Path,write,sys,root
from jr_tail import dot,mul
from scipy.interpolate import RectBivariateSpline
from functools import lru_cache
import tempfile,subprocess
from math import ceil,pi

@lru_cache(2)
def shape(kind,v,n=24,m=16,d=3):
    return reach(kind,n,m,d,v)[:2]
def deriv(n,h):
    def dx(x,k):
        return (8*(np.roll(x,-1,k)-np.roll(x,1,k))-np.roll(x,-2,k)+np.roll(x,2,k))/(12*h)
    a=dx(np.pad(n,((2,2),(0,0),(0,0)),mode='reflect'),0)[2:-2]
    b=dx(n,1)
    return a,b
def K(n):return np.stack([-n[...,1],n[...,0],n[...,2]*0],-1)
def moments(n,V,h,vol,a,dx=None):
    X,Y=deriv(n,h) if dx is None else dx
    xr=1+dot(X,X);yz=1+dot(Y,Y);xy=dot(X,Y)
    C=xr*yz-xy**2
    r=dot(X,V);s=dot(Y,V)
    ir=(yz*r-xy*s)/C
    iz=(xr*s-xy*r)/C
    inv=V-mul(ir,X)-mul(iz,Y)
    D=C*(1-dot(V,inv))
    if D.min()<=0:raise ValueError(('inadmissible',D.min()))
    H=C/np.sqrt(D)
    P=-H*dot(inv,Y)
    b=np.sqrt(1-a*a)
    Q=H*dot(inv,K(n))-a/b
    W=H-1/b-a*Q
    return np.array([np.sum(vol*t)for t in (P,Q,W)]),W,P,Q

def prepare(g,y,h,r,z,vol,e=0.,kick=0.,match='',control=None,taper=23.,custom=None):
    a=g.a
    ng,yg=(g,y) if custom is None else custom
    Z=z/(1+e)
    c=getpoints(ng,yg,r.ravel(),np.abs(Z).ravel()).reshape(*r.shape,2)
    c[...,1]*=np.sign(Z)
    f=bell((np.hypot(r,Z)-taper)/6)
    c=mul(f,c-[1.,0.])+[1.,0.]
    l=1+dot(c,c)
    n=mul(1/l,np.concatenate([2*c,(2-l)[...,None]],axis=-1))
    X,Y=deriv(n,h)
    k=K(n)
    v0=a*k-mul(kick*np.exp(-(r*r+z*z)/9),np.array([1.,0.,0.])-mul(n[...,0],n))
    u=mul(np.exp(-((r*r+z*z)/81)**2),k)
    def create(x):
        V=v0-x[0]*Y
        if len(x)>1:V=V+x[1]*u
        V=V-mul(dot(V,n),n)
        t=moments(n,V,h,vol,a,(X,Y))[0]
        return V,t
    x=[g.v]
    if match:
        ii=len(match)
        if ii==2:x.append(.0)
        res=root(lambda t:create(t)[1][:ii]-control[:ii],x,tol=1.e-11)
        if abs(res.fun).max()>1.e-7:raise ValueError(res.message)
        x=res.x
    V,t=create(x)
    return np.concatenate([n,V],axis=-1),t,np.array(x).tolist()

def find_loops(n,h):
    # All bilinear candidates, refined on an independent cubic interpolant.
    c=n[...,:2]
    def hit(b):
        a,b1,d,e=b[:-1,:-1],b[1:,:-1],b[:-1,1:],b[1:,1:]
        return (a|b1|d|e)&(~a|~b1|~d|~e)
    pts=np.argwhere(hit(c[...,0]<0)&hit(c[...,1]<0))
    loops=[]
    for i,j in pts:
        x=np.arange(max(0,i-3),min(len(n),i+5))
        z=np.arange(max(0,j-3),min(n.shape[1],j+5))
        if min(len(x),len(z))<4:continue
        X=x*h;Z=(z-n.shape[1]//2)*h
        S=[RectBivariateSpline(X,Z,n[x[:,None],z[None,:],f])for f in range(3)]
        sol=root(lambda u:[b.ev(*u).item()for b in S[:2]],[h*(i+.5),h*(j+.5-n.shape[1]//2)])
        if abs(sol.fun).max()>1.e-7:continue
        p,q=sol.x
        if not (X[0]<=p<=X[-1]and Z[0]<=q<=Z[-1]):continue
        if any(np.hypot(p-r[0],q-r[1])<.1*h for r in loops):continue
        b=min(p*.75,2*h)
        t=np.linspace(0,2*np.pi,65)
        u=[p+b*np.cos(t),q+b*np.sin(t)]
        w=S[0].ev(*u)+1j*S[1].ev(*u)
        angle=np.angle(w[1:]*np.conj(w[:-1]))
        loops.append([p,q,S[2].ev(p,q).item(),float(np.sum(angle)/(2*np.pi)),float(abs(angle).max())])
    return sorted(loops,key=lambda u:u[1])
def read(exe,td,q,h,dt,T,delta,a,spin,r,z,vol,v,norm=True,shift=False):
    R,Z=q.shape[0]-1,q.shape[1]
    src=td/'y.bin';dest=td/'o.bin'
    q.tofile(src)
    steps=round(T/dt);st=round(delta/dt)
    if abs(steps*dt-T)>1e-8 or abs(st*dt-delta)>1e-8:raise ValueError('time grid')
    args=[exe,src,dest,R,Z,h,dt,a,steps,st,spin,int(shift),2 if norm else 3]
    subprocess.run(list(map(str,args)),check=True)
    records=[]
    with dest.open('rb') as f:
        for i in range(steps+1):
            if i%st==0 or i==steps:
                w,p,u,md,mx,dmin,cs,nerr,verr=np.fromfile(f,'<f8',9).tolist()
                y=np.fromfile(f,'<f8',q.size).reshape(q.shape)
                n=y[...,:3];V=y[...,3:]
                data,W,P,Q=moments(n,V,h,vol,a)
                error=max(abs(data-[p,u,w]))
                if error>1e-6:raise ValueError('diagnostics')
                t=i*dt
                mask=r*r+(z-v*t)**2<=12**2
                mov=np.array([np.sum(vol*mask*x)for x in (P,Q,W)])
                wcent=np.sum(vol*z*W)/w
                nweight=n[...,2]**2*vol
                xcent=np.sum(z*nweight)/nweight.sum()
                loops=find_loops(n,h)
                records.append(dict(t=t,W=w,P=p,Q=u,W12=mov[2],P12=mov[0],Q12=mov[1],
                    cw=wcent,c3=xcent,r3=np.sqrt(np.sum((z-xcent)**2*nweight)/nweight.sum()),
                    theta=np.arccos(np.clip(cs,-1,1))*180/pi,D=dmin,norm=nerr,vel=verr,
                    loops=loops,s3=float(n[...,2].max()),polemin=float(np.min(np.hypot(n[...,0],n[...,1]))),
                    check=error))
            f.seek(48*Z,1)
        if f.tell()!=dest.stat().st_size:raise ValueError('extra data')
    return records
def grid(h,width=0.):
    R=int(ceil((32+width)/h/2))*2;Z=int(ceil((36+width)/h))*2
    r,z=np.meshgrid(np.arange(R+1)*h,(np.arange(Z)-Z//2)*h,indexing='ij')
    vol=2*pi*r*h*h*np.where(np.arange(R+1)%2,4,2)[:,None]/3
    vol[-1]*=.5
    return r,z,vol
def task(td,kind,v,h,operations,T=12,delta=1,dt=None,rot=True,norm=True,shift=True,width=0.,mesh=(24,16,3),taper=23.,provider=None):
    if dt is None:dt=1./ceil(5./h-1.e-9)
    g,y=shape(kind,v,*mesh)
    r,z,vol=grid(h,width)
    ref,c0,_=prepare(g,y,h,r,z,vol,taper=taper)
    for name,e,kick,match in operations:
        custom=provider(g,y,name) if provider else None
        q,t,x=prepare(g,y,h,r,z,vol,e,kick,match,c0,taper,custom)
        b=read(td/'meridian',td,q,h,dt,T,delta,g.a,g.a if rot else 0.,r,z,vol,v,norm,shift)
        row=dict(kind=kind,name=name,a=g.a,v=v,mesh=list(mesh),h=h,dt=dt,T=T,taper=taper,box=[r[-1,0],h*r.shape[1]],
            rot=rot,norm=norm,shift=shift,e=e,kick=kick,match=match,x=x,c0=c0.tolist(),c=t.tolist(),series=b)
        end=b[-1];u0=b[0]
        row.update(dP=max(abs(s['P']-u0['P'])for s in b),dW=max(abs(s['W']-u0['W'])for s in b),
            dQ=max(abs(s['Q']-u0['Q'])for s in b),
            z3=end['c3']-u0['c3']-v*T,zw=end['cw']-u0['cw']-v*T)
        print(name,kind,v,h,dt,'D θ W P',np.round([end['D'],end['theta'],row['dW'],row['dP']],6),
            'loops',sorted(set(len(u['loops']) for u in b)),np.round([s[:2] for s in end['loops']],5).tolist(),flush=True)
        yield row
def compile_solver(td):
    subprocess.run(['c++','-O3','-std=c++17',str(HERE.parent/'axis'/'meridian.cpp'),'-o',str(td/'meridian')],check=True)
base=('base',0.,0.,'')
tests=[base,('short',-.03,0.,'PQ'),('long',.03,0.,'PQ')]
push=[base,('toward',0.,.045,''),('away',0.,-.045,'')]
def main(key,dest):
    with tempfile.TemporaryDirectory() as d:
        td=Path(d);compile_solver(td)
        rows=[]
        def go(*args,**kw):
            for x in task(td,*args,**kw):
                rows.append(x);write(dest,rows)
        if key=='release':
            for j in (1,2):
                for h in (.25,.2,.125):go(j,.60,h,tests[:1] if j==1 else tests)
        elif key=='push':
            for h in (.2,.125,.1):go(2,.72585,h,push,8,.4,dt=h/5)
        elif key=='near':
            for h in (.125,.1,.08):
                go(2,.72425,h,push,2.,.2,dt=.2/ceil(1./h))
        elif key=='pilot':
            go(2,.6,.25,tests,T=6.)
            go(2,.72585,.2,push,4,.4)
        else:raise KeyError(key)
if __name__=='__main__':
    key=sys.argv[1]
    dest=Path(sys.argv[2]) if len(sys.argv)>2 else HERE/('jr-'+key+'.json')
    main(key,dest)
