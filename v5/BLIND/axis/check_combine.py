"""Independent Cartesian quadrature, structured checks and optional fresh solutions."""
from pathlib import Path
import tempfile,sys,json,copy
import numpy as np
from scipy.special import roots_legendre
from combine import HERE,a,b,OLD,seed
from combine_read import all_cases,need,CASES
from combine_proof import source
from forward import pulse
import hashlib

def cartesian(n,num):
    v,w=roots_legendre(n)
    r=54.*(1+v);z=14.4*(1+v)
    wt=4*np.pi*54.*14.4*r[:,None]*w[:,None]*w
    F=seed(r,z,OLD,num/25.)
    N=F[...,:3];V=F[...,3:]
    need(abs(N-pulse(r,z)[...,:3]).max()<2.e-14,'same field')
    d=1.e-28
    X=pulse(r+1j*d,z)[...,:3].imag/d
    Z=pulse(r,z+1j*d)[...,:3].imag/d
    B=np.stack((V,X,Z),axis=-2)
    M=B @ B.swapaxes(-1,-2)+np.diag([-1.,1.,1.])
    D=-np.linalg.det(M)
    need(D.min()>.78 and abs((N*V).sum(-1)).max()<1.e-13,'admissible data')
    pi=-np.sqrt(D)[...,None]*(np.linalg.inv(M)@B)[...,0,:]
    S=-(pi*Z).sum(-1)
    Q=np.cross(N,pi)[...,2]
    H=(pi*V).sum(-1)+np.sqrt(D)
    W=H-a*Q-b
    Z3=np.cross(N,Z)[...,2]
    need(Q.min()>.0008 and np.min(W-abs(b*S+a*Z3))>=-1.e-12,'pointwise')
    return [float((k*wt).sum()) for k in (W,S,b*S-W,Q-a/b,Z3)]

def bounds():
    tab=json.loads((HERE/'combine_bounds.json').read_text())
    for num in (2,4):
        r=tab[str(num)]
        need(hashlib.sha256(source(num).encode()).hexdigest()==r['sha256'],'interval source')
        need(r['D_lower']>.78,'interval D')
        # At delta=.08 the clipping transition is too narrow for n=174 or n=278.
        for n in (384,512):
            ans=cartesian(n,num)
            for x,(l,h)in zip(ans,r['bounds'],strict=True):need(l<=x<=h,(num,n,l,x,h))
        w,p,g,q,z=r['bounds']
        need((.946<g[0]<g[1]<.948 if num==2 else -.911<g[0]<g[1]<-.91),'gap')
        height=np.sqrt(max(0.,1.-(w[1]/(b*p[0]))**2))
        print(num,'cartesian',ans,'minimum |max| certificate',height)

def check(d):
    need(set(d)==set(case[0]for case in CASES),'case list')
    summary={}
    for case in CASES:
        k,h,delta,T=case[:4];A=d[k]
        duty=1 if k!='control' else -1
        need(A['h']==h and abs(A['dt']-h/(10 if k=='dt'else 5))<1.e-13 and
             A['delta']==delta and A['project']==(k!='free') and
             A['box']==([63.,162.] if k=='wide'else [54.,144.]),'controls')
        need(A['initial_speed']>.00155 and A['initial_q']>.0008,'positive start')
        need(len(A['timezero'])==len(A['timepolar'])==1,'axis events')
        z=A['timezero'][0];p=A['timepolar'][0]
        need(z['degree']==-1 and z['edge']>.001 and z['det']<0. and
             ((.14<z['t']<.15) if duty==1 else (.28<z['t']<.29)),'stop')
        need(p['degree']==-1 and p['det']<0 and p['m']>.995 and 6.3<p['x']<6.45,'birth')
        series=A['history']
        need(len(series)==41,'time count')
        for n,row in enumerate(series):
            expected=int(n>=8)
            need(abs(row['t']-n*.9)<1.e-10 and len(row['polar'])==row['index']==expected,'coverage')
            need(row['minD']>.71 and row['min_dot']>.97 and 0<=row['high']<2.e-6 and
                 0<=row['norm']<1.1e-5 and 0<=row['tangent']<3.e-6,'resolution')
            need((b*row['P']-row['W'])*duty>.88,'finite sign')
            for obs in 'WPQ':
                need(abs(row[obs]/series[0][obs]-1.)<1.5e-4,'constant')
            if expected:
                t=row['polar'][0]
                need(t['edge']>.04 and t['degree']==1 and t['m']>.995 and
                     t['det']>.01 and t['moment']>.01 and t['w']>0.,'regular')
        ring=[row['polar'][0]for row in series[20:]]
        pos=np.asarray([[p['x'],p['z']] for p in ring])
        u,j=[np.array([p[x] for p in ring])for x in ('u','work')]
        times=np.arange(20,41)*.9
        speed=np.gradient(pos,times,axis=0,edge_order=2)
        err=lambda x:float(np.linalg.norm(x-u)/np.linalg.norm(u))
        phase=np.unwrap([p['angle'] for p in ring])-a*times
        need(6.9<pos[-1,0]<7.1 and err(speed)<.001 and .30<err(j)<.33,'motion')
        summary[k]=(p['x'],*pos[-1],float(np.polyfit(times,pos[:,1],1)[0]),
                    err(speed),err(j),float(np.ptp(phase)))
    for k in ('fine','dt','wide','free'):
        diff=abs(np.array(summary['mid'][:4])-summary[k][:4])
        need(np.max(diff)<(.003 if k=='fine' else .0001),('convergence',k,diff))
    return summary

def compare(x,y):
    if type(x)==dict:
        need(set(x)==set(y),'fields')
        for k in x:
            if k!='last_sha256':compare(x[k],y[k])
    elif type(x)==list:
        for i,j in zip(x,y,strict=True):compare(i,j)
    elif type(x)==float:need(abs(x-y)<1.e-7*(1+abs(x)),'replay tolerance')
    else:need(x==y,'replay')

def rejects(data):
    cases=[('free',('project',),True),('control',('delta',),.08),('fine',('initial_q',),0.),
       ('wide',('box',),[54.,144.]),('mid',('timezero',),[]),('dt',('timepolar',0,'degree'),1),
       ('mid',('history',9,'polar'),[]),('mid',('history',0,'W'),900.),
       ('mid',('history',40,'polar',0,'edge'),0.),('wide',('history',10,'high'),.1),
       ('control',('history',36,'polar',0,'u'),[0.,0.]),('fine',('history',23,'minD'),0.)]
    for k,path,value in cases:
        new=copy.deepcopy(data);q=new[k]
        for a1 in path[:-1]:q=q[a1]
        q[path[-1]]=value
        try:check(new)
        except ArithmeticError:continue
        raise ArithmeticError(('missed control',k,path))
    print('negative controls',len(cases))

if __name__=='__main__':
    data=json.loads((HERE/'combined.json').read_text())
    bounds()
    for k,v in check(data).items():print(k,np.round(v,8))
    if '--tamper'in sys.argv:rejects(data)
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory()as tmp:r=all_cases(Path(tmp),True)
        check(r);compare(data,r)
        print('full replay within tolerance')
    print('combined launch PASS')
