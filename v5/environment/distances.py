"""Frozen-curve comparison only. External distance models are not premises of the S2 solver.
python distances.py OBS_DIR output.json [--fetch]
"""
from pathlib import Path
import math,json,sys,hashlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import cholesky,solve_triangular,cho_solve
from scipy.special import exp1
from scipy.optimize import minimize_scalar
HERE=Path(__file__).resolve().parent
PARAM=HERE/'data/inputs194.json'
C=299792.458
RD=147.09
PBASE=('https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/'
       '82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/')
DBASE=('https://raw.githubusercontent.com/CobayaSampler/bao_data/'
       'bb0c1c9009dc76d1391300e169e8df38fd1096db/')
def need(test,s):
    if not test:raise ValueError(s)
def hfile(f):
    with f.open('rb') as fd:return hashlib.file_digest(fd,'sha256').hexdigest()
def get(folder,expected,fetch):
    import urllib.request
    for name,q in expected.items():
        dest=folder/name
        if not dest.exists() and fetch:
            url=(PBASE if name.startswith('Pantheon')else DBASE+(''if '2024'in name else'desi_bao_dr2/'))+name
            folder.mkdir(parents=True,exist_ok=True)
            partial=dest.with_name(name+'.part')
            with urllib.request.urlopen(url,timeout=120)as r,partial.open('xb')as fd:
                total=0
                while data:=r.read(65536):
                    total+=len(data)
                    need(total<40000000,'size')
                    fd.write(data)
            need(hfile(partial)==q,'remote hash')
            partial.rename(dest)
        need(hfile(dest)==q,name)

class Curve:
    def __init__(self,name,pars,tol=2.e-11):
        # Reconstruct the external phenomenological histories with the rounded inputs as reported.
        self.h=pars['H0_km_s_Mpc'];self.name=name
        o=.315*(67.4/self.h)**2
        g=2.469e-5*(1+.2271073*3.044)*(100./self.h)**2
        if name=='M2':o=1.-g
        self.o=o;self.g=g
        self.extra=lambda y:1.-o-g+0.*y
        if name in ('M3a','M3b'):
            def rhs(N,U):
                m=o*math.exp(-3*N)
                s=max(U[0],0.)
                v=m+g*math.exp(-4*N)+s
                if name=='M3a':
                    x=pars['gamma_q_bare_c1']
                    return [pars['kappa']*(x*m-(1.-4*x)*s)/v]
                return [pars['kappa_load']*m/v**1.25-pars['kappa_relax']*s/v**2.25]
            res=solve_ivp(rhs,(-math.log1p(1.e9),0.),[0.],method='DOP853',
                          rtol=tol,atol=tol*.001,dense_output=True)
            need(res.success,'history')
            self.extra=lambda y:res.sol(-np.log(y))[0]
        self.today=float(self.H(0.)/self.h)
        need(abs(self.today-1.)<2.e-5,'rounded closure')
        sol=solve_ivp(lambda z,y:[C/self.H(z)],(0.,2.55),[0.],
                      method='DOP853',rtol=tol,atol=tol*1.e-3,dense_output=True)
        need(sol.success,'integral')
        self.D=lambda z:sol.sol(z)[0]
    def H(self,z):
        y=1.+z
        return self.h*np.sqrt(self.o*y**3+self.g*y**4+self.extra(y))
    def ratio(self,z,field):
        dm=self.D(z);dh=C/self.H(z)
        need(set(field)<={'DM','DH','DV'},'label')
        return np.where(field=='DM',dm,np.where(field=='DH',dh,np.cbrt(z*dm*dm*dh)))/RD
    def mu(self,zhd,zhel):
        return 5*np.log10((1.+zhel)*self.D(zhd))+25

def solve(Cov,vectors):
    # A symmetric positive definite covariance must work for all columns.
    skew=float(np.max(abs(Cov-Cov.T)))
    need(skew<2e-7 and np.all(np.diag(Cov)>0),'matrix')
    Cov+=Cov.T.copy()
    Cov*=.5
    L=cholesky(Cov,lower=True,check_finite=True)
    y=solve_triangular(L,vectors,lower=True)
    yy=cho_solve((L,True),vectors)
    err=float(np.max(abs(Cov@yy-vectors)))
    need(err<3.e-9,'solve')
    return y,dict(n=len(Cov),skew=skew,err=err)

def minimize(x,dx):
    amp=-float(dx@x)/float(dx@dx)
    y=x+amp*dx
    score=float(y@y)
    need(abs(float(dx@y))<1e-6,'orthogonality')
    def target(v):
        vec=x+v*dx
        return float(vec@vec)
    opt=minimize_scalar(target,bracket=(amp-.3,amp,amp+.3))
    need(opt.success and abs(opt.fun-score)<2e-7,'opt')
    return amp,score
def catalogue(folder,curves):
    t=folder/'Pantheon+SH0ES.dat'
    with t.open() as fd:cols=fd.readline().split()
    z,y,mb=np.loadtxt(t,skiprows=1,usecols=[cols.index(k)for k in ('zHD','zHEL','m_b_corr')],unpack=True)
    keep=z>.01
    need(len(z)==1701 and sum(keep)==1590,'data cut')
    n=len(z);z,y,mb=z[keep],y[keep],mb[keep]
    cov=folder/'Pantheon+SH0ES_STAT+SYS.cov'
    with cov.open()as fd:need(int(fd.readline())==n,'rows')
    mat=np.loadtxt(cov,skiprows=1).reshape(n,n)[np.ix_(keep,keep)]
    # No Cepheid substitution. One common unconstrained intercept per distance history.
    vec=np.stack([m.mu(z,y)-mb for m in curves]+[np.ones_like(mb)],axis=1)
    X,meta=solve(mat,vec)
    out={}
    for i,c in enumerate(curves):
        M,r=minimize(X[:,i],X[:,-1])
        out[c.name]=dict(M=M,chi=r,vs_M1=r-out['M1']['chi']if i else 0.)
    return dict(models=out,stats=meta,zmin=min(z),zmax=max(z))

def desi(folder,curves,version):
    base='desi_'+('2024_'if version==1 else '')+'gaussian_bao_ALL_GCcomb_'
    rows=np.loadtxt(folder/(base+'mean.txt'),dtype=str,skiprows=1)
    z,val=rows[:,0].astype(float),rows[:,1].astype(float)
    names=np.array([v.split('_')[0] for v in rows[:,2]])
    need(len(z)==11+version and np.all(np.diff(z)>=0.),'BAO dimensions')
    raw=np.loadtxt(folder/(base+'cov.txt'))
    vec=np.stack([m.ratio(z,names)for m in curves]+[val],axis=1)
    X,meta=solve(raw.copy(),vec)
    data={}
    for i,c in enumerate(curves):
        diff=X[:,i]-X[:,-1]
        k,res=minimize(-X[:,-1],X[:,i])
        chi=float(diff@diff)
        data[c.name]=dict(scale=k,chi=chi,diag=float(np.sum((vec[:,i]-val)**2/np.diag(raw))),
             profiled=res,vs_M1=chi-data['M1']['chi']if i else 0.,
             vs_M1_profiled=res-data['M1']['profiled']if i else 0.)
    return dict(models=data,stats=meta)

def rounded(curves,known):
    # Legacy independent-pair approximation in the note only, not for the published covariance.
    z=np.array([.295,.51,.51,.706,.706,.93,.93,1.317,1.317,1.491,2.33,2.33])
    kind=np.array('DV DM DH DM DH DM DH DM DH DV DM DH'.split())
    values=np.array([7.93,13.62,20.98,16.85,20.08,21.71,17.88,27.79,13.82,26.07,39.71,8.52])
    err=np.array([.15,.25,.61,.32,.6,.28,.35,.69,.42,.67,.94,.17])
    ans={}
    for m in curves:
        expected=known[m.name]['desi_dr1_chi2_12dof']
        val=float(sum(((m.ratio(z,kind)-values)/err)**2))
        need(abs(val-expected)<.01,'legacy forecast')
        ans[m.name]=dict(value=val,reported=expected)
    return ans
def report(directory,fetch=False):
    a=json.loads(PARAM.read_bytes())
    get(directory,a['hashes'],fetch)
    curves=[Curve(k,a['models'][k])for k in ('M1','M2','M3a','M3b')]
    q=.75
    gamma=lambda q:q*q*exp1(q*q)/(1.+math.exp(-q*q)-q*q*exp1(q*q))
    need(abs(gamma(q)-a['models']['M3a']['gamma_q_bare_c1'])<1e-6,'bare coefficient')
    test=np.geomspace(.01,2.4,71)
    err={}
    for c in curves:
        strict=Curve(c.name,a['models'][c.name],tol=2.e-13)
        eps=max(abs(c.D(test)/strict.D(test)-1))
        need(eps<5.e-9,'distance')
        err[c.name]=dict(h0_ratio=c.today,max_error=eps,late_component=float(c.extra(1.0)))
    return dict(raw=hfile(PARAM),model_checks=err,
        gamma_if_q_is_dilution=[(q,float(gamma(q)))for q in (.75,.05,5.446e-4,1.e-20)],
        replay=rounded(curves,a['models']),DR1=desi(directory,curves,1),
        DR2=desi(directory,curves,2),Pantheon=catalogue(directory,curves))
if __name__=='__main__':
    dest=Path(sys.argv[2])
    d=report(Path(sys.argv[1]),'--fetch'in sys.argv[3:])
    with dest.open('x')as file:json.dump(d,file,allow_nan=False,indent=2)
    for k in ('DR1','DR2','Pantheon'):
        print(k,d[k]['stats'])
        for key,x in d[k]['models'].items():print(key,*[round(x[i],4)for i in ('chi','profiled','scale','vs_M1') if i in x])
