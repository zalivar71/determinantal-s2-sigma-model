"""No archived profiles, no target radius, momentum or exterior amplitude in the residual."""
from open_jr import Grid,write,HERE
from jr_follow import core,extend,np,Path,sys
def setup(v,n,m,scale=6.,degree=3,a=.6):
    return Grid(a,v,n,m,scale,degree,degree+1,1.)
def seed(grid,kind,R,A):
    angle=np.linspace(0,grid.end,grid.shape[0])
    s=(grid.scale*np.tan(angle)[:,None])
    t=np.sin(np.linspace(0.,np.pi/2,grid.shape[1]))[None,:]
    if kind=='loop':
        r=s**2-R**2;z=2*R*s*t
        zz=2*R*A
        fac=np.sqrt(r*r+z*z+zz*zz)+zz
        u=r/fac-1
        g=z/fac
    elif kind=='wave':
        u=-A/(1+(s/R)**2)**2
        g=A*(s/R)*t/(1+(s/R)**2)**1.5
        if A>=1:raise ValueError('initial pole possible')
    else:raise ValueError(kind)
    # Compactly attenuate the initial guess only. The operator always extends to infinity.
    x=np.clip((s/R-3)/2.,0.,1.)
    fade=1-x**3*(10+x*(6*x-15))
    h=(1+(s/grid.scale)**2)**(-.5*grid.power)
    return grid.pack(np.stack(np.broadcast_arrays(fade*u/h**2,fade*g/h),-1))
def tryonce(kind,v,r,A,n=18,m=12,degree=2):
    grid=setup(v,n,m,degree=degree)
    y0=seed(grid,kind,r,A)
    out=dict(kind=kind,guess=[r,A],v=v,n=n,m=m,d=degree,c0=core(grid,y0),W0=grid.read(y0)['W'])
    try:
        y,tr=grid.solve(y0,steps=24)
        row=extend(grid,y,tr,kind)
        out['sol']=row
        print(kind,v,r,A,'P,W,min',round(row['P'],6),round(row['W'],6),round(row['core']['min'],5),'nit',len(tr),flush=True)
    except ValueError as exc:
        out['failed']=str(exc)
        print(kind,v,r,A,'fail',str(exc)[:65],flush=True)
    return out
if __name__=='__main__':
    dest=Path(sys.argv[1])if len(sys.argv)>1 else HERE/'jr-seeds.json'
    tasks=[('loop',.48,5.,1.3),('loop',.48,5.5,1.8)]+[('wave',.78,r,A)for A in (.50,.75)for r in (2.,4.,6.)]
    rows=[]
    for args in tasks:
        rows.append(tryonce(*args))
        write(dest,rows)
