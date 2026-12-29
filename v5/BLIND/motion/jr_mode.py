"""Solve the gyroscopic normal-mode pencil for a growing shape perturbation.
The speed is fixed only for the change of coordinates, not in the perturbation.
"""
from jr_index import label,second,assemble,analyse,neg,sparse,np,splu,reach,Path,write,HERE,sys
from open_jr import dot,mult,J,dircos,gradient
from scipy.optimize import brentq

def su(z,a,v):
    c,r,g,t=z[...,:2],z[...,2:4],z[...,4:6],z[...,6:]
    w=t+a*J(c)-v*g
    mu=4/(1+dot(c,c))**2
    rg,rw,gw=[dot(J(p),q)for p,q in ((r,g),(r,w),(g,w))]
    D=1+mu*(dot(r,r)+dot(g,g)-dot(w,w)+mu*(rg*rg-rw*rw-gw*gw))
    fw=-w-mult(mu,mult(rw,J(r))+mult(gw,J(g)))
    return mult(mu/np.sqrt(D),fw)
def terms(g,y):
    z=g.jet(y).astype(complex)
    z=np.concatenate((z,z[...,:2]*0),axis=-1)
    Jx=np.empty(z.shape[:-1]+(2,8))
    for k in range(8):
        z[...,k]+=1.e-23j
        Jx[...,k]=su(z,g.a,g.v).imag*1.e23
        z[...,k]-=1.e-23j
    S=g.obj[...,:2,:].reshape(-1,g.order**2*2,g.ell)
    Jx*=g.w[...,None,None]
    D=S.transpose(0,2,1)@(Jx[...,:6]@g.obj).reshape(S.shape)
    M=-S.transpose(0,2,1)@(Jx[...,6:]@g.obj[...,:2,:]).reshape(S.shape)
    return (D.transpose(0,2,1)-D),M
def couple(cells,dest,X):
    i=np.broadcast_to(cells[:,:,None],X.shape).ravel()
    j=np.broadcast_to(dest[:,None,:],X.shape).ravel()
    good=(i>=0)&(j>=0)
    return sparse.coo_matrix((X.ravel()[good],(i[good],j[good]))).tocsc()
def matrices(g,y,m):
    blocks=second(g,y);D,M=terms(g,y)
    pair=[label(g,r,m)for r in (False,True)]
    A=[assemble(g,blocks,r,m)[1]for r in (False,True)]
    C=[couple(ids,ids,M)for p,ids in pair]
    B=couple(pair[0][1],pair[1][1],D)
    return A,B,C,[p for p,x in pair]
def matrix(A,B,C,s):
    return sparse.bmat([[A[0]+s*s*C[0],s*B],[-s*B.T,A[1]+s*s*C[1]]],format='csc')
def solve(A,B,C):
    # For A_e>0, A_o with one negative direction solve the symmetric Schur problem.
    # A border in the negative space avoids evaluating a determinant near zero.
    dim=A[0].shape[0]
    scale=np.sqrt(np.maximum(A[1].diagonal(),1e-20))
    sc=sparse.diags(1/scale)
    from scipy.sparse.linalg import eigsh
    low=-1e-5
    while neg(sc@A[1]@sc,low)>0:low*=4
    t,V=eigsh((sc@A[1]@sc).tocsc(),k=1,sigma=low,which='LM',
               v0=np.random.default_rng(42).normal(size=len(scale)),tol=1e-11)
    u=V[:,0]*scale
    u*=np.sign(u[abs(u).argmax()])
    b=sparse.csc_matrix(np.r_[np.zeros(dim),u][:,None])
    rhs=np.r_[np.zeros(b.shape[0]),1.]
    def fun(z,both=False):
        L=matrix(A,B,C,z)
        T=sparse.bmat([[L,-b],[b.T,None]],format='csc')
        x=splu(T,permc_spec='MMD_AT_PLUS_A').solve(rhs)
        if both:return x,L
        return float(x[-1])
    val=brentq(fun,0.,1.,xtol=2e-11)
    x,L=fun(val,True);x=x[:-1]
    even,odd=x[:dim],x[dim:]
    r=float(np.linalg.norm(L@x)/(np.linalg.norm(A[0]@even)+np.linalg.norm(A[1]@odd)))
    energy=[float(e@(a@e)) for e,a in zip((even,odd),A)]
    mass=[float(e@(c@e))for e,c in zip((even,odd),C)]
    return dict(rate=val,residual=r,energy=energy,mass=mass,work=sum(energy)+val**2*sum(mass)),(even,odd)
def eigen(g,y,m=2):
    A,B,C,ids=matrices(g,y,m)
    n=list(map(neg,A))
    row=dict(mesh=[g.nr,g.nt,g.deg],v=g.v,m=m,indices=n,negative_mass=list(map(neg,C)))
    if n==[0,1]:
        out,ev=solve(A,B,C)
        row.update(out)
        E,O=[np.r_[x,0.][idx]for idx,x in zip(ids,ev)]
        return row,(E,O)
    return row,None
def check(g,y):
    # Independently differentiate the lab determinant wrt a stereo perturbation.
    from jr_tail import mul
    rng=np.random.default_rng(577)
    z=g.jet(y).reshape(-1,6)[::11]
    q=np.column_stack([z,np.zeros((len(z),4))])
    def direct(q):
        c,r,d,u,phi=[q[...,k:k+2] for k in range(0,10,2)]
        N,X,Z=dircos(c,r,d)
        V=a*np.concatenate([J(N[...,:2]),np.zeros_like(N[...,2:])],axis=-1)-v*Z
        _,U,P=dircos(c,u,phi);V+=U
        B=np.eye(3)+sum(w[...,None]*w[...,None,:]for w in (X,Z,P))-V[...,None]*V[...,None,:]
        return np.sqrt(np.linalg.det(B))-a*v/np.sqrt(1-a*a)*d[...,1]
    a,v=g.a,g.v
    vec=rng.normal(size=q.shape)
    vec/=np.linalg.norm(vec,axis=1)[:,None]
    grad=np.column_stack([gradient(z,a,v)[0],su(q[:,:8],a,v),np.zeros((len(q),2))])
    e1=abs(direct(q+1e-21j*vec).imag*1e21-dot(grad,vec)).max()
    h=.0005
    D2=lambda t:(direct(q+t*vec)+direct(q-t*vec)-2*direct(q))/t**2
    actual=(4*D2(h)-D2(2*h))/3
    S,L=second(g,y)
    H=S.reshape(-1,6,6)[::11];G=L.reshape(-1,2,2)[::11]*g.quad[2].ravel()[::11,None,None]**2
    test=lambda a,b:np.einsum('ij,ijk,ik->i',a,b,a)
    terms=test(vec[:,:6],H)+test(vec[:,8:],G)
    f=q[:,:8]+1e-23j*vec[:,:8]
    d=su(f,a,v).imag*1.e23
    d0=su(q[:,:8]+1e-23j*vec[:,:8]*[0,0,0,0,0,0,1,1],a,v).imag*1.e23
    terms+=dot(2*d-d0,vec[:,6:8])
    return dict(first=float(e1),second=float(np.max(abs(actual-terms))),N=len(z))
if __name__=='__main__':
    dest=Path(sys.argv[1])if len(sys.argv)>1 else HERE/'jr-mode.json'
    rows=[]
    for n,m,d in [(18,12,2),(24,16,3),(32,22,3)]:
        g,y,tr=reach(2,n,m,d,.6)
        row,ee=eigen(g,y)
        row.update(test=check(g,y))
        rows.append(row);write(dest,rows);print(row,flush=True)
