"""Open checks. Re-read multipoles on a fixed shell and differentiate stationary observables."""
from open_jr import Grid,single,profile,show,write,np,HERE,dircos,dot,gradient
from scipy.optimize import brentq
import sys,json,hashlib
from pathlib import Path
scales={600:6.,260:5.,95:6.,450:9.,900:12.}
def core(grid,y):
    # Locate equatorial zeros, check derivative in Cartesian target components.
    def raw(x,z=0.):
        x,z=np.broadcast_arrays(np.atleast_1d(x),z)
        u=grid.sample(y,np.hypot(x,z/grid.gamma),np.arctan2(z/grid.gamma,x))
        return 2*u/(1+dot(u,u))[:,None]
    r=grid.scale*np.linspace(0,6,1501)
    u=raw(r)[:,0]
    changes=np.nonzero(u[1:]*u[:-1]<0)[0]
    roots=[]
    for i in changes:
        x=brentq(lambda x:raw(x)[0,0],r[i],r[i+1])
        d=grid.scale*1.e-5
        xr=float((raw(x+d)[0,0]-raw(x-d)[0,0])/(2*d))
        xz=float((raw(x,d)[0,1]-raw(x,0.)[0,1])/d)
        roots.append(dict(r=x,N1r=xr,N2z=xz,det=xr*xz))
    return dict(roots=roots,n0=raw(0.)[0].tolist(),min=float(u.min()))
def extend(grid,y,trace,label,reread=False):
    row=grid.read(y)
    row.update(label=label,trace=trace,core=core(grid,y),coefficient_hash=hashlib.sha256(y.tobytes()).hexdigest())
    row['far']=[grid.far(y,r) for r in (2,4,8,16,32,64,128,256) if not grid.wall or grid.scale*r<grid.wall]
    if reread:
        chk=Grid(grid.a,grid.v,grid.nr,grid.nt,grid.scale,grid.deg,grid.order+2,grid.power,grid.wall)
        row['more']=chk.read(y)
        row['weak_residual']=float(np.linalg.norm(chk.vector(y)[0]))
    return row
def refine(label,n,m,scale=None,order=4,power=1.,wall=0.,degree=3):
    sc=scales[label] if scale is None else scale
    row,g,y=single(label,n,m,sc,degree,order,power,wall)
    return extend(g,y,row['trace'],label,True)
def motion(label,n,m,ds=0.001,da=0.001,deg=3,order=4):
    row,g,y=single(label,n,m,scales[label],deg,order,1.)
    a,v=g.a,g.v
    def compute(x,b):
        grid=Grid(b,x,n,m,g.scale,deg,order,1.)
        sol,tr=grid.solve(y)
        m1=extend(grid,sol,tr,label)
        m1['action']=m1['W']-x*m1['P']
        m1['radius']=next((h['r']for h in m1['core']['roots']),0.)
        return m1
    base=compute(v,a)
    c=[compute(v-ds,a),compute(v+ds,a)]
    d=[compute(v,a-da),compute(v,a+da)]
    sub=lambda rows,step,k:(rows[1][k]-rows[0][k])/(2*step)
    dv={k:sub(c,ds,k)for k in ('P','Q','E','W','Av','action','radius')}
    dr={k:sub(d,da,k)for k in dv}
    return dict(label=label,n=n,m=m,dv=ds,da=da,row=base,v_neighbours=c,a_neighbours=d,v_grad=dv,a_grad=dr,
        ev=dv['action']+base['P'],ea=dr['action']+base['Q'],comm=dv['Q']-dr['P'],
        slope=dv['W']/dv['P'],relax=dv['P']-base['launch'])
def runner(tag,dest):
    file=Path(dest)/('jr-'+tag+'.json')
    todo=dict(profiles=[(k,n,m)for n,m in [(24,16),(36,24)]for k in scales]+[(600,36,24,L)for L in (4.,9.)]+[
              (600,36,24,6.,4,2.),(600,36,24,6.,4,1.,192.),(600,36,24,6.,4,1.,384.),(600,48,32)],
              slopes=[(k,24,16)for k in scales]+[(600,36,24,.0005,.0005),(95,36,24,.0005,.0005)])
    rows=json.loads(file.read_text())if file.exists()else[]
    for task in todo[tag][len(rows):]:
        row=(refine if tag=='profiles'else motion)(*task)
        rows.append(row);write(file,rows)
        t=row if tag=='profiles'else row['row']
        print(task, 'P A',round(t['P'],4),round(t['Av'],4),'read',round(t['far'][3][1],4),'flow',round(t['flow'],6),
                  'slope',round(row.get('v_grad',{}).get('P',0.),4),flush=True)
if __name__=='__main__':runner(sys.argv[1],Path(sys.argv[2])if len(sys.argv)>2 else HERE)
