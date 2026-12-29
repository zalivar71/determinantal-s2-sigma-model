"""Continuum bounds with directed rounding from the previously frozen Gauss code."""
from combine import HERE,OLD,smooth_cost,evaluate
import sys,json,hashlib,subprocess,tempfile
from pathlib import Path
import numpy as np

def need(ok,name):
    if not ok:raise ArithmeticError(name)

def source(num):
    # Reuse the complete Gauss and interval primitives, including mass matrix and tail.
    cpp=(HERE/'pulse_bound.cpp').read_text()
    old=' F vx=-v*sx,vy=a*c-v*sy;'
    new=""" F d=I(1)+rr*rx*rx+sx*sx,f=rr*rx*ry+sx*sy;
 // d>=1 analytically. Special bound when intervals straddle the zero of x.
 d[0].l=max(d[0].l,1.);
 F vx=-b*sx, corr=f*vx/d, x=a*c-b*sy-corr;
 I delta=I(NUM)/I(25);
 F w=x*x+(delta*delta)*(a-x)*(a-x);
 I minw=(delta*delta*a*a)/(I(1)+delta*delta);
 w[0].l=max(w[0].l,minw.l);
 if(w[0].l>w[0].r)throw BadD();
 F vy=corr+(x+root(w))*I(.5);""".replace('NUM',str(num))
    need(num in (2,4) and cpp.count(old)==1,'template')
    return cpp.replace(old,new)

def proof(num,tol=.01):
    with tempfile.TemporaryDirectory()as name:
        dest=Path(name)
        cpp=dest/'main.cpp';exe=dest/'test'
        cpp.write_text(source(num))
        subprocess.run(['clang++','-O3','-std=c++17','-Wall','-Wextra','-ffp-contract=off','-fno-fast-math',
                        str(cpp),'-o',str(exe)],check=True)
        ans=json.loads(subprocess.check_output([str(exe),str(tol)]))
        ans['sha256']=hashlib.sha256(cpp.read_bytes()).hexdigest()
    return ans

def check(num,v):
    a0=.25
    need(v['D_lower']>=.6,'cone')
    w,p,g,q,z=v['bounds']
    if num==2:need(.943<g[0]<g[1]<.951,'sign positive')
    else:need(-.915<g[0]<g[1]<-.905,'sign negative')
    need(w[0]>0. and p[0]>0. and w[0]+g[0]<=np.sqrt(1.-a0*a0)*p[1] and
        w[1]+g[1]>=np.sqrt(1.-a0*a0)*p[0],'identity')
    chk=smooth_cost(OLD,num/25.,448)
    for (lo,hi),slug in zip((w,p,g),('W','P','gap')):
        need(lo<=chk[slug]<=hi,('cross-check',slug,chk[slug],lo,hi))
    return chk
if __name__=='__main__':
    data={}
    for num in (2,4):
        v=proof(num,.0003 if '--fine'in sys.argv else .01)
        print(num,v,flush=True)
        v['independent']=check(num,v)
        data[str(num)]=v
    name=HERE/'combine_bounds.json'
    if '--save'in sys.argv:name.write_text(json.dumps(data,indent=2)+'\n')
    else:
        pre=json.loads(name.read_text())
        for k,r in data.items():
            need(r['sha256']==pre[k]['sha256'],'source')
            for (p,q),(u,v)in zip(r['bounds'],pre[k]['bounds'],strict=True):
                need(max(p,u)<=min(q,v),'compatibility')
