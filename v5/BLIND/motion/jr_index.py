"""Quadratic form of W-vP_z at the moving extrema, including broken reflection and azimuthal modes.
Matrix scale is nodal Jacobi. Only the signs and inertia are meaningful, not the numerical frequencies.
"""
from jr_cross import reach,np,sys,HERE,Path,write
from open_jr import dircos,gradient,dot,mult,J
from scipy import sparse
from scipy.sparse.linalg import eigsh,splu

def label(g,odd,m):
    nr,nt,two=g.shape
    table=np.arange(nr*nt*2).reshape(g.shape)
    b=int(odd)
    table[:,0,1-b]=-1
    table[0,:,:]=-1
    if not m:table[0,:,b]=b
    else:table[:,-1,:]=-1
    if g.wall:table[-1,:,:]=-1
    val,ids=np.unique(table,return_inverse=True)
    ids=ids.reshape(table.shape)-1
    d=g.deg;i,j=g.ij
    cells=np.stack([ids[d*i+x,d*j+y]for x in range(d+1)for y in range(d+1)],1)
    return ids,cells.reshape(len(i),-1)
def second(g,y):
    # Independent first jet in the original tangent space. The v dependent velocity
    # has been eliminated pointwise, it is not an independent trial component here.
    z=g.jet(y).astype(complex)
    H=np.empty(z.shape+(6,))
    for i in range(6):
        z[...,i]+=1.e-23j
        H[...,i]=gradient(z,g.a,g.v)[0].imag*1.e23
        z[...,i]-=1.e-23j
    c=z[...,:2].real
    n,x,w=dircos(c,z[...,2:4].real,z[...,4:6].real)
    _,t,u=dircos(c,np.eye(2)[0]+c*0,np.eye(2)[1]+c*0)
    v=g.a*np.concatenate([J(n[...,:2]),np.zeros_like(n[...,2:])],axis=-1)-g.v*w
    L=np.eye(3)+sum(vv[...,None]*vv[...,None,:]for vv in (x,w))-v[...,None]*v[...,None,:]
    basis=np.stack([t,u],axis=-1)
    ang=(basis.swapaxes(-1,-2)@np.linalg.solve(L,basis))*(np.sqrt(np.linalg.det(L))/g.quad[2]**2)[...,None,None]
    return H,ang

def assemble(g,blocks,odd,m):
    H,ang=blocks
    ids,cells=label(g,odd,m)
    T=H.copy()
    T[...,:2,:2]+=ang*m*m
    T*=g.w[...,None,None]
    S=g.obj.reshape(-1,g.order**2*6,g.ell)
    local=S.transpose(0,2,1)@(T @ g.obj).reshape(S.shape)
    i=np.broadcast_to(cells[:,:,None],local.shape).ravel()
    j=np.broadcast_to(cells[:,None,:],local.shape).ravel()
    valid=(i>=0)&(j>=0)
    q=sparse.coo_matrix((local.ravel()[valid],(i[valid],j[valid]))).tocsc()
    if not (odd or m):
        if not np.array_equal(ids,g.index):raise ValueError('map')
    return ids,(q+q.T)*.5

def neg(mat,s=0.):
    if s:mat=mat-s*sparse.eye(mat.shape[0],format='csc')
    d=splu(mat.tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0,
           options={'Equil':False,'SymmetricMode':True})
    if not np.array_equal(d.perm_r,d.perm_c):raise ValueError('pivot')
    return int(np.sum(d.U.diagonal()<0))
def analyse(g,blocks,odd,m):
    ids,A=assemble(g,blocks,odd,m)
    diag=1/np.maximum(abs(A.diagonal()),1.e-20)**.5
    scale=sparse.diags(diag,format='csc')
    B=(scale@A@scale).tocsc()
    nc=neg(B)
    # Verify a lower bound before shift-invert. Extract the actual smallest values.
    low=-1.e-5
    while neg(B,low)>0:low*=4
    D,V=eigsh(B,k=max(4,nc+2),sigma=low,which='LM',v0=np.random.default_rng(42).normal(size=len(diag)),tol=1.e-10)
    r=np.linalg.norm(B@V-V*D,axis=0)
    if np.max(r)>1e-7:raise ValueError('eig residual')
    ten=V*diag[:,None]
    return dict(m=m,odd=odd,N=len(diag),count=nc,vals=D.tolist(),error=float(r.max()),lower=low),ids,ten
def test(g,y,upto):
    blocks=second(g,y);out=[]
    for m in range(0,upto+1):
        for odd in (False,True):
            a,idx,V=analyse(g,blocks,odd,m)
            out.append(a)
            if not (m or odd):
                A=assemble(g,blocks,0,0)[1]
                err=np.max(abs((A-g.vector(y,True)[-1]).data),initial=0)
                if err>1e-7:raise ValueError(err)
    return out
if __name__=='__main__':
    dest=Path(sys.argv[1])if len(sys.argv)>1 else HERE/'jr-index.json'
    rows=[]
    for n,m,d in [(18,12,2),(24,16,3)]:
        for i in (1,2):
            g,y,tr=reach(i,n,m,d,.6)
            modes=test(g,y,4)
            rows.append(dict(kind=i,v=g.v,mesh=[n,m,d],modes=modes))
            write(dest,rows)
            for x in modes:
                print(i,n,x['m'],('odd'if x['odd']else 'even'),x['count'],np.round(x['vals'][:4],8),flush=True)
