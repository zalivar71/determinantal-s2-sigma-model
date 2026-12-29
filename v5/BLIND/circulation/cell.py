"""Standard library cross-check of the small branch and the supplied coefficients."""
import math as m
import json
from pathlib import Path
from copy import deepcopy
base=Path(__file__).parent
def need(test,key):
    if not test:raise ValueError(key)
def read(file):return json.loads((base/file).read_text())
lam=.6
beta=lam*m.sqrt(2/3)
radius=5/beta
def bessel(n,x):
    term=total=(x/2)**n
    for j in range(1,27):
        term*=-x*x/(4*j*(j+n))
        total+=term
    return total
def limiting():
    l,h=3.,4.
    for _ in range(54):
        j=(l+h)/2
        if bessel(1,j)>0:l=j
        else:h=j
    k=lam/m.sqrt(3)
    return k,k*abs(bessel(0,j)),j/beta
def quad(n):
    for i in range(n):
        t=m.cos(m.pi*(i+.75)/(n+.5))
        for _ in range(9):
            p,q=0.,1.
            for j in range(1,n+1):p,q=q,((2*j-1)*t*q-(j-1)*p)/j
            d=n*(p-t*q)/(1-t*t)
            t-=q/d
        yield (1+t)/2,1/((1-t*t)*d*d)
def field(row,r,zeta):
    # Evaluate the series by recurrence, including the radial factor at the axis.
    k=row['k']
    t=2*(r/radius)**2-1
    w=[2*j+1 for j in range(row['M'])]
    co=[m.cos(zeta*j) for j in w]
    dz=[-k*j*m.sin(zeta*j) for j in w]
    u,v,du,dv=1.,t,0.,1.
    F=P=Q=0.
    for C in row['coeff']:
        y=m.fsum(x*z for x,z in zip(C,co,strict=True))
        F+=r*y*u
        P+=y*(u+4*(r/radius)**2*du)
        Q+=r*u*m.fsum(x*z for x,z in zip(C,dz,strict=True))
        u,v,du,dv=v,2*t*v-u,dv,2*v+2*t*dv-du
    return F,P,Q
def local(row,r,z):
    f,p,q=field(row,r,z)
    a=row['a']
    b=m.sqrt(1-a*a)
    s=m.sin(f)
    L=m.sqrt((1+(1/(r*r)-lam**2)*s*s)/(1+p*p+q*q))
    delta=L*(1+p*p+q*q)-b
    return (p*p*L+(s/r)**2/L)/2,q*q*L,delta,delta+lam*(lam+a)*s*s/L,(lam+a)*s*s/(r*L)
def integrate(row,n):
    k=row['k']
    grid=list(quad(n))
    sums=[0.]*4
    wall=[]
    for z,w in grid:
        z*=m.pi/2
        R=7.82
        for _ in range(4):
            f,p,q=field(row,R,z)
            R-=f/p
        f,p,q=field(row,R,z)
        need(abs(f)<1e-10 and p<0 and 7.8<R<7.9,'face')
        wall.append(m.sqrt(1-row['a']**2)-1/m.sqrt(1+p*p+q*q))
        for u,v in grid:
            r=u*R
            values=local(row,r,z)
            dv=2*m.pi**2*r*R*w*v/k
            need(values[3]>0 and values[4]>0,'current')
            for j in range(4):sums[j]+=values[j]*dv
    need(min(wall)<0<max(wall),'signed face')
    return [v/row['eps']**2 for v in sums]
def check(row,n):
    out=integrate(row,n)
    for k,v in zip(('px','pz','D','W'),out):
        need(abs(row[k]-v)<1e-7,k)
    need(max(out[:3])-min(out[:3])<1e-7,'balance')
    w,j=local(row,1/beta,0)[-2:]
    need(abs(2*m.pi*w/(beta*j)-row['period'])<1e-8,'clock')
    return out
def probe(extra):
    for lev in extra:
        for i,r in enumerate(lev['rows']):
            def flux(f):return f*(r['L']+f*r['Q'])
            need(abs(flux(1)-r['flux'])<1e-10 and abs(flux(.5)-r['half'])<1e-10,'partition')
            need(flux(.5)>0 and (flux(1)<0 if i==0 else flux(1)>0),'first prediction')
            if i==0:need(.70<-r['L']/r['Q']<.71,'change')
def periodic():
    data=read('periodic.json')
    for s in data['even']:
        k=s['k']
        B=6*(2*k*k-1)
        C=1-k*k
        need(abs(k*m.sqrt(-B*(B+4*C))/8-s['want'])<1e-10,'slow rate')
    need(abs(data['even'][1]['rate']-data['even'][1]['want'])<1e-5,'projection')
    need(len(data['first'])==8 and min(abs(s['actual']/s['false_want']-1) for s in data['first'])>.2,'retain failed estimate')
    for s in data['axial']:
        a=2*s['k']**2-1
        d=a-s['d']
        det=((d-.5)*(d+a/2)-.75*a*a)*((d+.5)*(d-a/2)-.75*a*a)
        need(det<0 and abs(s['e003fine']-s['want'])<3e-6,'axial shift')
    print('PASS separate periodic branch | leading rate and five shifted determinants')
def main():
    periodic()
    data=read('s649.json')
    extra=read('more649.json')
    lm=limiting()
    need(max(abs(v-data['linear'][-1][k]) for v,k in zip(lm,('k0','a0','R')))<1e-11,'limit')
    probe(extra)
    for row in data['cells']:
        check(row,16)
    row=data['cells'][-1]
    result=check(row,22)
    for key in ['a','coeff','period']:
        bad=deepcopy(row)
        if key=='coeff':bad[key][0][0]+=.001
        else:bad[key]*=.9
        try:check(bad,16)
        except ValueError:continue
        raise ValueError('accepted '+key)
    bad=deepcopy(extra)
    bad[-1]['rows'][0]['Q']=0
    try:probe(bad)
    except ValueError:pass
    else:raise ValueError('lost quadratic term')
    print('PASS connected cell | six coefficient sets, four rejected changes',lm,result)
if __name__=='__main__':main()
