"""Free release of a real perturbation of a travelling wave.
The independent lab time solver is not told either the eigenvalue or the basis.
"""
from jr_live import (np,HERE,Path,write,sys,shape,compile_solver,tempfile,grid,
                     getpoints,bell,K,deriv,mul,dot,read,moments)
from open_jr import dircos
from jr_spectrum import pencil,modes
from scipy.ndimage import shift
from functools import lru_cache
import copy

@lru_cache(2)
def osc(v):
    g,y=shape(2,v)
    pen=pencil(g,y,0)
    sigma=.032+.126j if v>.7 else .034+.15j
    roots,ok=modes(pen,sigma,2)
    a,b,e,vec=min(roots,key=lambda r:abs(complex(r[0],r[1])-sigma))
    if e>1.e-6 or abs(complex(a,b)-sigma)>.003:raise ValueError((a,b,e))
    vec=vec*np.exp(-1j*np.angle(vec[abs(vec).argmax()]))
    E,O=pen[-1]
    d=int(E.max())+1
    return g,y,complex(a,b),[np.r_[vec[:d],0][E],np.r_[vec[d:],0][O]],e
def test(td,v,h,T,eps=.001,taper=23.):
    g,y,lam,ev,err=osc(v)
    r,z,vol=grid(h,taper-23.)
    def sample(data,parity):
        w=copy.copy(g);w.unpack=lambda u:data
        b=getpoints(w,None,r.ravel(),abs(z.ravel())).reshape(*r.shape,2)-[1.,0.]
        b[...,1-parity]*=np.sign(z)
        return b
    u0=sample(g.unpack(y),0)
    win=bell((np.hypot(r,z)-taper)/6)
    c=mul(win,u0)+[1.,0.]
    b=mul(win,sample(ev[0],0)+sample(ev[1],1))
    b/=np.max(2*np.linalg.norm(b,axis=2)/(1+dot(c,c)))
    n0,F,G=dircos(c,b.real,-b.imag)
    wt=vol*(r**2+z**2<8**2)
    dotw=lambda x,y:float(np.sum(wt*dot(x,y)))
    gram=np.array([[dotw(x,y)for y in (F,G)]for x in (F,G)])
    d=[];starts=[];rows=[]
    for sgn in (1,-1):
        m=eps*sgn
        n,w,_=dircos(c+m*b.real,m*(lam*b).real,0*c)
        V=g.a*K(n)-g.v*deriv(n,h)[1]+w
        V=V-mul(dot(n,V),n)
        starts.append(moments(n,V,h,vol,g.a)[0])
        q=np.concatenate([n,V],-1)
        dt=h/5
        rec=read(td/'meridian',td,q,h,dt,T,2,g.a,g.a,r,z,vol,v,True,True)
        with (td/'o.bin').open('rb') as f:
            snaps=[]
            for x in rec:
                f.seek(9*8,1)
                N=np.fromfile(f,'<f8',q.size).reshape(q.shape)[...,:3]
                width=int(np.ceil(9./h))
                mid=r.shape[1]//2
                off=round(x['t']*v/h)
                sl=N[:width+5,mid+off-width-4:mid+off+width+4,:]
                val=sl if x['t']==0 else shift(sl,(0.,off-x['t']*v/h,0.),order=5)
                snaps.append(val[:width,4:-4].copy())
                f.seek(round(2/dt)*q.shape[1]*48,1)
            d.append(snaps)
        rows.append(rec)
    ans=[]
    for k,item in enumerate(rows[0]):
        L=(d[0][k]-d[1][k])/(2*eps)
        X=np.zeros_like(n0);X[:width,mid-width:mid+width]=L
        coeff=np.linalg.solve(gram,[dotw(X,F),dotw(X,G)])
        zfit=complex(*coeff)
        t=item['t']
        pred=np.exp(lam*t)
        defect=X-(F*zfit.real+G*zfit.imag)
        ans.append(dict(t=t,fit=coeff.tolist(),theory=[pred.real,pred.imag],factor=abs(zfit),ratio=abs(zfit/pred),
            phase_err=float(np.angle(zfit/pred)),res=float(np.sqrt(dotw(defect,defect)/dotw(X,X))),
            D=min(u[k]['D']for u in rows),theta=max(u[k]['theta']for u in rows)))
    print(v,h,eps,'rate',lam,'end',ans[-1],flush=True)
    return dict(v=v,h=h,dt=dt,T=T,eps=eps,taper=taper,root=[lam.real,lam.imag],
        residual=err,Mcond=float(np.linalg.cond(gram)),initial=np.array(starts).tolist(),series=ans)
def main(dest):
    with tempfile.TemporaryDirectory()as d:
        td=Path(d);compile_solver(td);rows=[]
        for args in ((.6,.2,8.),(.6,.125,8.),(.72425,.125,8.),(.72425,.1,8.),(.72425,.125,8.,.0005)):
            rows.append(test(td,*args));write(dest,rows)
if __name__=='__main__':main(Path(sys.argv[1])if len(sys.argv)>1 else HERE/'jr-osc.json')
