"""Reconstruct the local solution and two different balances. Standard library only."""
import math as m
from copy import deepcopy
from pathlib import Path
import json

O, slope = -.6, .24

def need(ok,name):
    if not ok:
        raise ValueError(name)

def lattice(n):
    step = 1/n
    cubic = -slope**3/12 - O*O*slope*(1-slope*slope)/8
    f,p = slope*step+cubic*step**3, slope+3*cubic*step**2
    def accel(r,f,p):
        s = m.sin(f)
        L = 1/r**2-O**2
        U = 1+L*s*s
        need(U>0,'profile domain')
        return (1+p*p)*(L*s*m.cos(f)/U-p*(1/r-s*s/(r**3*U)))
    yield (0,0,slope)
    for i in range(1,7*n//5+1):
        r=i/n
        yield r,f,p
        h=step/2
        a=accel(r,f,p)
        q=p+h*a
        b=accel(r+h,f+h*p,q)
        t=p+h*b
        c=accel(r+h,f+h*q,t)
        v=p+step*c
        d=accel(r+step,f+step*t,v)
        f,p=f+step*(p+2*q+2*t+v)/6,p+step*(a+2*b+2*c+d)/6

def measure(r,f,p,a):
    s=m.sin(f)
    g=s/r if r else slope
    L=m.sqrt((1+g*g-O*O*s*s)/(1+p*p))
    H=(1+g*g)/L
    b=m.sqrt(1-a*a)
    w=H-a*O*s*s/L-b
    x=-(L+(1-O*O*s*s)/L)/2
    z=-(1+p*p)*L
    T=2*m.pi*L*w/((a-O)*g*g)
    return dict(ell=L,W=w,Mx=H+x,Mz=H+z,X=x+b,Z=z+b,
                K=(p*p*L+g*g/L)/2,T=T)

def evaluate(n):
    samples=list(lattice(n))
    edge=6*n//5
    inner=2*n//5
    a1=m.sqrt(1-measure(*samples[edge],0)['ell']**2)
    result=[]
    for a in (0.,.6,a1):
        data=[measure(*v,a) for v in samples]
        def integral(key,start=0):
            return 4*m.pi/(3*n)*m.fsum((1 if j in (start,edge) else 4 if j%2 else 2)*
                    samples[j][0]*data[j][key] for j in range(start,edge+1))
        times=[r['T'] for r in data[inner:edge+1]]
        row={key:integral(key) for key in ('Mx','Mz','X','Z','K')}
        row.update(a=a,wall=m.sqrt(1-a*a)-data[edge]['ell'],lo=min(times),hi=max(times),band=integral('W',inner))
        if a==.6:
            def zero(i):
                t=data[i]['T']
                return (i+(10*m.pi-t)/(data[i+1]['T']-t))/n
            roots=[zero(i) for i in range(edge,len(data)-1) if data[i]['T']<=10*m.pi<data[i+1]['T']]
            need(len(roots)==1,'one sampled crossing')
            row.update(rstar=roots[0])
        result.append(row)
    return result

def audit(rows):
    for line in rows:
        for r in line:
            need(all(m.isfinite(v) for v in r.values()),'finite')
            need(abs(r['X']-2*m.pi*1.2**2*r['wall'])<1e-8,'side integral')
            need(abs(r['X']-r['Z']-r['K'])<1e-11 and abs(r['Mx']-r['Mz']-r['K'])<1e-11,'split')
            need(0<r['lo']<r['hi'] and r['band']>0,'positive return')
        need(line[0]['hi']<line[1]['lo'] and line[1]['wall']<-.18,'two clocks')
        need(abs(line[2]['wall'])<1e-12 and line[2]['Z']<-.45,'end residual')
    quiet,rot,wall=rows[-1]
    need(abs(rot['rstar']-1.331799565)<1e-6 and abs(rot['band']-2.18565251)<2e-7,'turn')
    need(abs(wall['K']-.453569797)<2e-8 and abs(wall['a']-.115851137)<1e-8,'calibration')
    need(max(abs(z[k]-y[k]) for z,y in zip(rows[-1],rows[-2]) for k in z)<2e-6,'refinement')

def main():
    rows=[evaluate(n) for n in (200,400,800)]
    audit(rows)
    for k,i in [('band',1),('Mx',1),('K',0),('Z',2),('wall',2),('rstar',1)]:
        bad=deepcopy(rows)
        bad[-1][i][k]+=1
        try:audit(bad)
        except ValueError:continue
        raise ValueError('accepted change '+k)
    base=Path(__file__).parent
    if (base/'s648.json').is_file():
        for ref,line in zip(json.loads((base/'s648.json').read_text())['layers'][-1]['data'],rows[-1][2:0:-1]):
            for k,v in [('mx','Mx'),('mz','Mz'),('wall','wall'),('flat','X'),('axis','Z'),('a','a')]:
                need(abs(ref[k]-line[v])<2e-5,'tensor comparison '+k)
    print('PASS radial reconstruction | three steps, six rejected changes')
    return rows

if __name__=='__main__':
    print(json.dumps(main()[-1],indent=2))
