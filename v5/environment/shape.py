"""Profile a flat reference shape on the same distances. Run offline after distances.py."""
import sys,json,runpy
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.linalg import solve_triangular,cholesky
from scipy.special import roots_legendre
p=Path(__file__).resolve().parent
lib=runpy.run_path(str(p/'distances.py'))
folder=Path(sys.argv[1])
conf=json.loads((p/'data/inputs194.json').read_text())
lib['get'](folder,conf['hashes'],False)
saved=json.loads((p/'data/sky194.json').read_text())
models={name:lib['Curve'](name,conf['models'][name]) for name in ('M1','M3a','M3b')}
# Independent flat reference integral, radiation and H0 fixed as in M1.
def flat(z,om,n=48):
    x,w=roots_legendre(n)
    def E(u):
        return np.sqrt(1+om*((1+u)**3-1)+models['M1'].g*((1+u)**4-1))
    unit=lib['C']/models['M1'].h
    return unit*z/2*(1/E(z[:,None]*(x+1)/2)@w),unit/E(z)
def score(v,d,L,add=False):
    a=solve_triangular(L,np.ones(len(v)) if add else v,lower=True)
    b=solve_triangular(L,d-v if add else d,lower=True)
    coeff=(b@a)/(a@a)
    residual=b-coeff*a
    return float(residual@residual)
def run():
    path=lambda s:folder/('desi_gaussian_bao_ALL_GCcomb_'+s+'.txt')
    table=np.loadtxt(path('mean'),dtype=str,skiprows=1)
    z,data=table[:,0].astype(float),table[:,1].astype(float)
    names=np.array([v.split('_')[0] for v in table[:,2]])
    cov=np.loadtxt(path('cov'))
    fixed={k:c.ratio(z,names) for k,c in models.items()}
    def predict(o):
        dm,dh=flat(z,o)
        return np.where(names=='DM',dm,np.where(names=='DH',dh,np.cbrt(z*dm*dm*dh)))/lib['RD']
    def fit(fn):
        grid=np.linspace(.05,.6,56)
        vals=np.array([fn(x) for x in grid])
        i=int(vals.argmin())
        if not 0<i<len(grid)-1:raise ValueError('grid boundary')
        sol=minimize_scalar(fn,bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1e-10})
        if not sol.success or sol.fun>vals[i]+1.e-7:raise ValueError('matter fraction')
        return dict(omega=float(sol.x),chi=float(sol.fun))
    rows=[]
    for drop in [None,*np.unique(z)]:
        keep=z!=drop if drop is not None else np.ones(len(z),bool)
        L=cholesky(cov[np.ix_(keep,keep)],lower=True)
        def bao(v):return score(v[keep],data[keep],L)
        ref=fit(lambda o:bao(predict(o)))
        rows.append(dict(drop=drop,ref=ref,**{k:bao(v) for k,v in fixed.items()}))
        if drop is None:
            for k in models:
                if abs(rows[-1][k]-saved['DR2']['models'][k]['profiled'])>1e-6:raise ValueError(k)
            fullL=L
    dat=folder/'Pantheon+SH0ES.dat'
    with dat.open() as f:header=f.readline().split()
    zh,ze,mb=np.loadtxt(dat,skiprows=1,usecols=[header.index(k) for k in ('zHD','zHEL','m_b_corr')],unpack=True)
    sel=zh>.01
    C=np.loadtxt(folder/'Pantheon+SH0ES_STAT+SYS.cov',skiprows=1).reshape(len(zh),-1)
    Ls=cholesky(C[np.ix_(sel,sel)],lower=True)
    def sn(dm):return score(5*np.log10((1+ze[sel])*dm)+25,mb[sel],Ls,True)
    estimates={k:sn(c.D(zh[sel])) for k,c in models.items()}
    for k,s in estimates.items():
        if abs(s-saved['Pantheon']['models'][k]['chi'])>1.e-6:raise ValueError(k)
    total=fit(lambda o:score(predict(o),data,fullL)+sn(flat(zh[sel],o)[0]))
    return dict(dr2=rows,sn=estimates,combined_reference=total,combined_delta={k:rows[0][k]+estimates[k]-total['chi'] for k in estimates})
print(json.dumps(run(),allow_nan=False,indent=2))
