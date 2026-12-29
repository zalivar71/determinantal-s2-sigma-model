"""Find loss of the polar chart on the axis. Increasing t is not involved."""
from jr_curve import getpoints,locate,setup,seed,solve_branch,start,root,np,Path,write,HERE,sys
from scipy.special import expit
from scipy.optimize import brentq

def bell(t):
    x=np.clip(t,1e-12,1-1e-12)
    return expit(1/x-1/(1-x))
def alternative(g,kind,cut):
    R,A=(4,.5)if kind==1 else (6,.75)
    s=g.scale*np.tan(np.linspace(0,g.end,g.shape[0]))[:,None]
    t=np.sin(np.linspace(0,np.pi/2,g.shape[1]))[None,:]
    u=s/R
    h=(1+(s/g.scale)**2)**(-.5*g.power)
    f=bell((u-3)/2) if cut else 1.
    return g.pack(np.stack(np.broadcast_arrays(-A*f/(1+u*u)**2/h**2,A*f*t*u/(1+u*u)**1.5/h),-1))
def reach(kind,n,m,d,v,step=.01):
    g,y,tr=start(kind,n,m,d,.78)
    for s in np.linspace(.78,v,max(0,int(np.ceil((.78-v)/step-1e-9)))+1)[1:]:
        g,y,tr=solve_branch(g,y,s)
    return g,y,tr
def index(g,y,r,z):
    t=np.linspace(0,2*np.pi,129)
    b=.5*min(r,abs(z)or r,1.)
    u=z+b*np.sin(t)
    c=getpoints(g,y,r+b*np.cos(t),abs(u))
    p=c[:,0]+1j*np.sign(u)*c[:,1]
    d=np.angle(p[1:]*np.conj(p[:-1]))
    return [float(d.sum()/(2*np.pi)),float(abs(d).max()),float(abs(p).min())]
def threshold(kind,n,m,d):
    g,y,tr=start(kind,n,m,d,.78)
    seeds=[]
    for cut in (False,True):
        u=alternative(g,kind,cut)
        try:
            q,trace=g.solve(u,steps=24)
            seeds.append(dict(bell=cut,P=g.read(q)['P'],same=float(np.max(abs(q-y))),nit=len(trace)))
        except ValueError as ex:seeds.append(dict(bell=cut,error=str(ex)))
    for s in np.linspace(.78,.72,7)[1:]:
        g,y,tr=solve_branch(g,y,s)
    cache={}
    def at(v):
        if float(v) not in cache:cache[float(v)]=solve_branch(g,y,v)
        return cache[float(v)]
    def error(x):
        v=x[0]
        u,b,_=at(v)
        return getpoints(u,b,0.,0. if kind==1 else x[1])[0,:kind]
    sol=root(error,[.711] if kind==1 else [.724,.95],tol=1.e-10)
    if np.linalg.norm(sol.fun)>2e-8:raise ValueError(sol)
    vc=float(sol.x[0])
    f,h,t=at(vc)
    q=f.read(h)
    out=dict(kind=kind,mesh=[n,m,d],seeds=seeds,v=vc,z=float(sol.x[-1])if kind==2 else 0.,err=float(np.linalg.norm(sol.fun)),
             P=q['P'],W=q['W'],E=q['E'],D=q['Dmin'],samples=[])
    for dv in (.002,.0005,-.0005,-.002,-.008):
        a,b,log=at(vc+dv)
        info=locate(a,b,8)
        rz=[(pt['r'],0.)for pt in info['roots']]+[(r,j*z)for r,z,D in info['upper']for j in (-1,1)]
        out['samples'].append(dict(dv=dv,reg=log[-1]['rel'],rz=rz,loops=info['total'],
            scale=[-r*r/dv for r,z in rz],deg=[index(a,b,r,z)for r,z in rz]))
    return out
if __name__=='__main__':
    dest=Path(sys.argv[1])if len(sys.argv)>1 else HERE/'jr-cross.json'
    rows=[]
    for mesh in [(18,12,2),(24,16,3),(32,22,3)]:
        for i in [1,2]:
            t=threshold(i,*mesh);rows.append(t);write(dest,rows)
            print(i,mesh,t['v'],t['z'],t['P'],t['seeds'],[b['scale']for b in t['samples']],flush=True)
