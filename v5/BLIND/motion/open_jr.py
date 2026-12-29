"""Stationary meridional P2/P3 solve with a free multipole at infinity.
Only variational derivatives enter the solver. No dipole target in the residual.
"""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from jr_tail import HERE,profile,splines,metrics,write
from pathlib import Path
import math,sys

def J(q):return np.stack((-q[...,1],q[...,0]),axis=-1)
def dot(x,y):return np.sum(x*y,axis=-1)
def mult(c,u):return c[...,None]*u

def gradient(z,a,v):
    """Gradient wrt c,r,z of sqrt(D)-v*p0*partial_z(c_2) in one stereo chart."""
    c,r,g=z[...,:2],z[...,2:4],z[...,4:]
    w=a*J(c)-v*g
    b=np.sqrt(1-a*a)
    l=1+dot(c,c)
    mu=4/l**2
    rg,rw,gw=[dot(J(p),q)for p,q in ((r,g),(r,w),(g,w))]
    U=dot(r,r)+dot(g,g)-dot(w,w)
    A=rg*rg-rw*rw-gw*gw
    D=1+mu*(U+mu*A)
    if np.min(D.real)<=0:raise ValueError(('D',np.min(D.real)))
    e=np.sqrt(D)
    fr=r+mult(mu,-mult(rg,J(g))+mult(rw,J(w)))
    fg=g+mult(mu,mult(rg,J(r))+mult(gw,J(w)))
    fw=-w-mult(mu,mult(rw,J(r))+mult(gw,J(g)))
    fc=-mult(2*(U+2*mu*A)/l,c)-a*J(fw)
    grad=mult(mu/e,np.concatenate([fc,fr,fg-v*fw],axis=-1))
    grad[...,5]-=v*a/b
    return grad,D

def rules(deg,x):
    grid=np.linspace(0,1,deg+1)
    ps=[np.poly1d(np.poly(grid[np.arange(deg+1)!=i])) for i in range(deg+1)]
    ps=[p/p(q)for p,q in zip(ps,grid)]
    return np.array([p(x)for p in ps]).T,np.array([p.deriv()(x)for p in ps]).T

def dircos(c,dr,dz):
    l=1+dot(c,c)
    N=mult(1/l,np.concatenate([2*c,(2-l)[...,None]],axis=-1))
    def dx(p):
        return mult(2/l,np.concatenate([p,np.zeros_like(l)[...,None]],axis=-1)-
            mult(dot(c,p),N+np.array([0.,0.,1.])))
    return N,dx(dr),dx(dz)

class Grid:
    def __init__(self,a,v,nr,nt,scale,deg=2,order=3,power=2.,wall=0.):
        if not 0<a<1 or v*v>=1-a*a or power<1:raise ValueError('subsonic only')
        self.a=a;self.v=v
        self.gamma=np.sqrt(1-v*v/(1-a*a))
        self.scale=scale;self.deg=deg;self.nr=nr;self.nt=nt
        self.order=order;self.power=power;self.wall=wall
        self.end=np.arctan(wall/scale) if wall else np.pi/2
        ns,na=deg*nr+1,deg*nt+1
        self.shape=(ns,na,2)
        idx=np.arange(ns*na*2).reshape(self.shape)
        idx[0,:,0]=0
        idx[:,0,1]=-1
        idx[0,:,1]=-1
        if wall:idx[-1,:,:]=-1
        vals,inv=np.unique(idx,return_inverse=True)
        self.index=(inv-1).reshape(idx.shape)
        self.size=len(vals)-1
        i,j=np.indices((nr,nt)).reshape(2,-1)
        self.ij=i,j
        self.map=np.stack([self.index[deg*i+x,deg*j+y]for x in range(deg+1)for y in range(deg+1)],axis=1).reshape(len(i),-1)
        self.ell=self.map.shape[1]
        q,w=np.polynomial.legendre.leggauss(order);q=(q+1)/2;w=w/2
        Q,R=np.meshgrid(q,q,indexing='ij')
        self.wq=np.outer(w,w).ravel()
        self.quad=self.rule(i[:,None],j[:,None],Q.ravel()[None,:],R.ravel()[None,:])
        self.obj=self.quad[0]
        self.w=self.quad[1]*self.wq[None,:]
    def rule(self,i,j,q,t):
        i,j,q,t=np.broadcast_arrays(i,j,q,t)
        ds=self.end/self.nr;dt=np.pi/(2*self.nt)
        s=self.scale*np.tan((i+q)*ds)
        angular=(j+t)*dt
        jac=ds*(self.scale+s*s/self.scale)
        co=np.cos(angular);si=np.sin(angular)
        rho=s*co;z=self.gamma*s*si
        w=4*np.pi*self.gamma*s*s*co*jac*dt
        F,dF=rules(self.deg,q);B,dB=rules(self.deg,t)
        # rules returns reversed axes for batched inputs, restore quadrature index order
        F=F.swapaxes(0,1);dF=dF.swapaxes(0,1);B=B.swapaxes(0,1);dB=dB.swapaxes(0,1)
        def tp(x,y):return (x[...,None]*y[...,None,:]).reshape(i.shape+(-1,))
        p=tp(F,B)
        ps=tp(dF,B)/jac[...,None]
        pt=tp(F,dB)/((s*dt)[...,None])
        A=np.zeros(i.shape+(6,self.ell))
        for k,r in enumerate([2*self.power,self.power]):
            f=(1+(s/self.scale)**2)**(-.5*r)
            df=-r*f*s/(self.scale**2+s*s)
            radial=f[...,None]*ps+df[...,None]*p
            cross=f[...,None]*pt
            A[...,k,k::2]=f[...,None]*p
            A[...,2+k,k::2]=co[...,None]*radial-si[...,None]*cross
            A[...,4+k,k::2]=(si[...,None]*radial+co[...,None]*cross)/self.gamma
        return A,w,rho,z,s,si
    def unpack(self,y):return np.r_[y,0.][self.index]
    def pack(self,f):
        m=self.index>=0
        x=np.empty(self.size);x[self.index[m]]=f[m]
        return x
    def loc(self,y):
        return np.r_[y,0.][self.map]
    def seed(self,data):
        t=np.linspace(0,self.end,self.shape[0])
        s=self.scale*np.tan(t)[:,None]
        phi=np.linspace(0,np.pi/2,self.shape[1])[None,:]
        rho=s*np.cos(phi);z=s*self.gamma*np.sin(phi)
        mask=(rho<data['r'][-1])&(abs(z)<data['z'][-1])
        Y=np.zeros(self.shape)
        q=np.stack([p.ev(rho[mask],z[mask])for p in splines(data)],axis=-1)
        u=q[:,:2]/(np.linalg.norm(q,axis=-1)+q[:,2])[:,None]
        Y[mask]=u-[1.,0.]
        f=(1+(s/self.scale)**2)**(-self.power*.5)
        Y[...,0]/=f**2;Y[...,1]/=f
        return self.pack(Y)
    def jet(self,y):
        z=np.einsum('tqij,tj->tqi',self.obj,self.loc(y))
        z[...,0]+=1.
        return z
    def vector(self,y,hessian=False):
        z=self.jet(y)
        g,D=gradient(z,self.a,self.v)
        b=np.einsum('tqij,tqi->tj',self.obj,mult(self.w,g))
        idx=self.map.ravel()
        vec=np.bincount(np.where(idx<0,self.size,idx),b.ravel(),minlength=self.size+1)[:-1]
        if not hessian:return vec,float(D.min())
        u=z.astype(complex)
        H=np.empty(z.shape+(6,))
        for k in range(6):
            u[...,k]+=1.e-23j
            H[...,k]=gradient(u,self.a,self.v)[0].imag*1.e23
            u[...,k]-=1.e-23j
        H*=self.w[...,None,None]
        S=self.obj.reshape(-1,self.order**2*6,self.ell)
        T=S.transpose(0,2,1)@(H @ self.obj).reshape(S.shape)
        I=np.broadcast_to(self.map[:,:,None],T.shape).ravel()
        U=np.broadcast_to(self.map[:,None,:],T.shape).ravel()
        ok=(I>=0)&(U>=0)
        A=sparse.coo_matrix((T.ravel()[ok],(I[ok],U[ok])),shape=(self.size,self.size)).tocsc()
        return vec,float(D.min()),A
    def solve(self,y,tol=1.e-10,steps=16,verbose=False):
        track=[]
        for _ in range(steps):
            g,d,A=self.vector(y,True)
            diag=np.maximum(abs(A.diagonal()),1.e-30)**.5
            n=float(np.linalg.norm(g/diag))
            if verbose:print('step',_,self.size,'norm',n,'D',d,flush=True)
            track.append(dict(rel=n,d=d,sym=float(np.max(abs((A-A.T).data),initial=0))))
            if n<tol:return y,track
            update=spsolve(A,-g)
            for k in range(14):
                r=2.**(-k)
                try:g1,d1=self.vector(y+r*update)
                except ValueError:continue
                if np.linalg.norm(g1/diag)<(1-r*.0001)*n:break
            else:raise ValueError(('line search',n))
            y=y+r*update
            track[-1]['fraction']=r
        raise ValueError(('iteration limit',track[-1]))
    def read(self,y):
        q=self.jet(y)
        N,U,V=dircos(q[...,:2],q[...,2:4],q[...,4:])
        _,w,r,z,s,t=self.quad
        m,u=metrics(N,U,V,self.a,self.v,self.w,r,z)
        m.update(nr=self.nr,nt=self.nt,scale=self.scale,deg=self.deg,quad=self.order,power=self.power,wall=self.wall)
        return m
    def sample(self,y,s,th):
        x=np.arctan(s/self.scale)/self.end*self.nr
        xt=th*(self.nt*2/np.pi)
        i=np.minimum(x.astype(int),self.nr-1)
        j=np.minimum(xt.astype(int),self.nt-1)
        q=x-i;t=xt-j
        f=rules(self.deg,q)[0];g=rules(self.deg,t)[0]
        u=self.unpack(y);d=0.
        for b in range(self.deg+1):
            for c in range(self.deg+1):d+=mult(f[...,b]*g[...,c],u[self.deg*i+b,self.deg*j+c])
        scale=(1+(s/self.scale)**2)**(-.5*self.power)
        return np.array([1.,0.])+d*np.stack([scale**2,scale],axis=-1)
    def far(self,y,ratio):
        t,wt=np.polynomial.legendre.leggauss(120);t=(1+t)/2;wt=wt/2
        s=self.scale*ratio
        f=self.sample(y,np.full_like(t,s),np.arcsin(t))
        dipole=s*s*2*f[:,1]/(1+dot(f,f))
        A=float(3*wt@(dipole*t))
        ratio=np.sqrt(np.sum(wt*(dipole-A*t)**2)/np.sum(wt*dipole**2))
        return [s,A,float(ratio)]

def single(label,n,m,scale,deg=2,order=3,power=2.,wall=0.,v=None,verbose=False):
    data=profile(label)
    grid=Grid(float(data['a']),float(data['v'])if v is None else v,n,m,scale,deg,order,power,wall)
    y,tr=grid.solve(grid.seed(data),verbose=verbose)
    row=grid.read(y)
    row.update(label=label,trace=tr,far=[grid.far(y,r)for r in (2,4,8,16,32,64,128,256) if not wall or scale*r<wall])
    return row,grid,y
def show(row):
    print(row['label'],row['nr'],row['nt'],row['power'],row['wall'],row['v'],len(row['trace']),np.round([row[x] for x in ('P','E','W','Q','flow','tr','tzz','Dmin','Av','Ag','surface','polemax')],6),flush=True)
    print('far',np.round(np.array(row['far'])[-3:],6).tolist(),flush=True)
if __name__=='__main__':
    row,grid,y=single(600,24,16,6.,verbose=True)
    show(row)
