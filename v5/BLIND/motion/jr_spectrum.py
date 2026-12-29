"""Targeted shift-invert search for unstable modes of the two extrema.
Absence in this finite sample is never a certificate of spectral stability.
"""
from jr_mode import (matrices,matrix,np,HERE,sys,write,Path,reach,splu,sparse)
from scipy.sparse.linalg import eigs,LinearOperator,ArpackNoConvergence

def pencil(g,y,m):
    (E,O),B,(H,T),ids=matrices(g,y,m)
    A=sparse.block_diag([E,O],format='csc')
    G=sparse.bmat([[None,B],[-B.T,None]],format='csc')
    C=sparse.block_diag([H,T],format='csc')
    return A,G,C,ids
def modes(pen,shift,count=8):
    A,G,C,ids=pen
    N=A.shape[0]
    D=G+shift*C
    L=splu((A+shift*D).tocsc(),permc_spec='MMD_AT_PLUS_A')
    def shift_inverse(x):
        f=x[:N]
        z=-L.solve(D@f+C@x[N:])
        return np.r_[z,f+shift*z]
    T=LinearOperator((N*2,N*2),matvec=shift_inverse,dtype=D.dtype)
    v0=np.random.default_rng(576).normal(size=2*N)
    try:
        mu,U=eigs(T,k=count,which='LM',v0=v0,tol=2e-8,ncv=28,maxiter=180)
        ok=True
    except ArpackNoConvergence as ex:
        mu,U=ex.eigenvalues,ex.eigenvectors
        ok=False
    out=[]
    for j,u in enumerate(mu):
        val=shift+1/u
        b=U[:N,j]
        w=A@b;o=val*(G@b);h=val**2*(C@b)
        err=np.linalg.norm(w+o+h)/(np.linalg.norm(w)+np.linalg.norm(o)+np.linalg.norm(h))
        out.append((float(val.real),float(val.imag),float(err),b))
    return out,ok
def run(g,y,m,shifts,k=8):
    p=pencil(g,y,m)
    table=[]
    for sigma in shifts:
        out,ok=modes(p,sigma,k)
        table.append(dict(shift=[float(sigma.real),float(sigma.imag)],ok=ok,vals=[x[:3]for x in out]))
    return table
def scan(dest,key):
    rows=[]
    if key=='pilot':
        args=[(2,v,18,12,2)for v in (.72425,.6)]
        shifts=[.04,.04+.08j,.04+.16j]
    elif key=='small':
        args=[(1,v,18,12,2)for v in (.72425,.6)]
        shifts=[.04,.04+.08j,.04+.16j]
    elif key=='refine':
        args=[(2,v,24,16,3)for v in (.72425,.6)]
        shifts=[.04,.04+.08j,.04+.16j]
    else:raise KeyError(key)
    for i,v,n,h,d in args:
        g,y,tr=reach(i,n,h,d,v)
        for m in (0,1,2):
            row=dict(kind=i,v=v,m=m,mesh=[n,h,d],table=run(g,y,m,shifts))
            rows.append(row);write(dest,rows)
            print(i,v,m,[(a['ok'],[(round(x,6),round(y,6))for x,y,e in a['vals'] if x>1e-4 and e<1e-5])for a in row['table']],flush=True)
if __name__=='__main__':
    k=sys.argv[1]
    scan(Path(sys.argv[2])if len(sys.argv)>2 else HERE/('jr-spec-'+k+'.json'),k)
