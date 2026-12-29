"""Vary speed of a free extremum. No time evolution or imposed winding."""
from jr_seed import setup,seed,np,write,Path,sys,HERE,core,extend
from scipy.optimize import root,minimize_scalar
import json

def getpoints(g,y,r,z):
    r,z=np.broadcast_arrays(np.atleast_1d(r),z)
    x=g.sample(y,np.hypot(r,z/g.gamma),np.arctan2(z/g.gamma,r))
    return x
def locate(g,y,sub=4):
    # q,angle are coordinates of the variational domain. Include z=0,
    # scan the upper half, check mirror through odd symmetry of N2.
    s=g.scale*np.tan(g.end*np.linspace(0,1,g.nr*g.deg*sub+1)[:-1])
    angle=np.linspace(0,1,g.nt*g.deg*sub+1)*np.pi/2
    R,T=np.meshgrid(s,angle,indexing='ij')
    q=g.sample(y,R.ravel(),T.ravel()).reshape(*R.shape,2)
    n3=(1-np.sum(q*q,axis=-1))/(1+np.sum(q*q,axis=-1))
    pos=np.unravel_index(np.argmax(n3),n3.shape)
    out=core(g,y)
    out.update(peak_grid=[float(R[pos]*np.cos(T[pos])),float(R[pos]*g.gamma*np.sin(T[pos]))],max3=float(n3.max()),
        min3=float(n3.min()),low1=float(q[...,0].min()),n30=float(n3[0,0]))
    def on_axis(x):
        c=getpoints(g,y,0.,x)[0]
        return -(1-c@c)/(1+c@c)
    j=int(n3[:,-1].argmax());ii=max(j-2,0);jj=min(j+2,len(s)-1)
    sol=minimize_scalar(on_axis,bounds=(s[ii]*g.gamma,s[jj]*g.gamma),method='bounded')
    out['peak_z']=[float(sol.x),float(-sol.fun)]if -sol.fun>n3[0,0]+1e-8 else [0.,float(n3[0,0])]
    corners=np.stack([q[i:i+len(s)-1,j:j+len(angle)-1]for i in [0,1]for j in [0,1]])
    ix=np.argwhere(np.all((corners.min(axis=0)<=0)&(corners.max(axis=0)>=0),axis=-1))
    extra=[]
    for i,j in ix:
        sm=(s[i]+s[i+1])/2;u=(angle[j]+angle[j+1])/2
        pt=[sm*np.cos(u),g.gamma*sm*np.sin(u)]
        def inside(x):
            r,z=x
            return getpoints(g,y,abs(r),abs(z))[0]*[1,np.sign(z) if z else 1]
        sol=root(inside,pt)
        r,z=abs(sol.x)
        if z>1e-6 and np.linalg.norm(sol.fun)<1e-7 and not any(np.hypot(r-t[0],z-t[1])<1e-5 for t in extra):
            d=1e-5*g.scale
            b=np.array([(inside(abs(sol.x)+h)-inside(abs(sol.x)-h))/(2*d)for h in np.eye(2)*d])
            extra.append([float(r),float(z),float(np.linalg.det(b))])
    out.update(cell_candidates=len(ix),upper=extra,total=len(out['roots'])+2*len(extra))
    return out
def start(kind,n=20,m=14,d=2,v=.78):
    g=setup(v,n,m,degree=d)
    y0=seed(g,'wave',4 if kind==1 else 6,.50 if kind==1 else .75)
    y,tr=g.solve(y0,steps=24)
    return g,y,tr
def solve_branch(g,y,v,steps=16):
    z=setup(v,g.nr,g.nt,scale=g.scale,degree=g.deg,a=g.a)
    f,tr=z.solve(y,steps=steps)
    return z,f,tr
def describe(g,y,tr):
    q=g.read(y)
    q.update(core=locate(g,y),trace=tr,far=g.far(y,32))
    return q
def path(kind,n,m,d,speeds,dest):
    g,y,tr=start(kind,n,m,d,float(speeds[0]))
    rows=[]
    def record():
        v=describe(g,y,tr)
        rows.append(v)
        write(dest,rows)
        t=v['core']
        print(kind,n,d,round(g.v,6),len(tr),'P W',round(v['P'],5),round(v['W'],4),'N(0),Nmax',round(t['n30'],4),round(t['max3'],4),'n',t['total'],'extra',np.round(t['upper'],3).tolist(),flush=True)
    record()
    for v in speeds[1:]:
        g,y,tr=solve_branch(g,y,float(v))
        record()
    return g,y,rows
if __name__=='__main__':
    dest=Path(sys.argv[2])if len(sys.argv)>2 else HERE
    cases={'first':(1,18,12,2,np.linspace(.78,.48,31)),
           'second':(2,18,12,2,np.linspace(.78,.48,31)),
           'first3':(1,24,16,3,np.linspace(.78,.48,31)),
           'second3':(2,24,16,3,np.linspace(.78,.48,31))}
    key=sys.argv[1]
    path(*cases[key],dest/('jr-'+key+'.json'))
