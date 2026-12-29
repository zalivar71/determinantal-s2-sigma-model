"""Independent directional tests. Standard library only."""
import json, math as m, runpy
from pathlib import Path
root=Path(__file__).resolve().parent
vector=runpy.run_path(str(root/'return_check.py'))['force']

def require(x,msg):
    if not x:
        raise ValueError(msg)

def check_close(x,y,err=2.e-11):
    require(m.isfinite(x) and abs(x-y)<=err,(x,y))

def projected(s,t,r=1.,d=0.):
    # Two equal weights at axial offsets +/-d on each side.
    x,z=m.sin(t),m.cos(t)
    f=[vector([r*x,0,r*z+u-w],[0,0,s]) for u in (-d,d) for w in (-d,d)]
    a,b=[m.fsum(row[k] for row in f)/4 for k in (0,2)]
    return a*x+b*z,a*z-b*x

def measure(s,d=0.):
    axis=projected(s,0,d=d)[0]
    side=projected(s,m.pi/2,d=d)[0]
    require(axis>0>side,'signs')
    lo,hi=0,m.pi/2
    for _ in range(60):
        t=(lo+hi)/2
        if projected(s,t,d=d)[0]>0:lo=t
        else:hi=t
    k=-axis/side
    tr=projected(s,t,d=d)[1]/axis
    return dict(speed=s,ratio=k,angle=m.degrees(t),transverse=tr,
                product=k*m.tan(t)**3,doubling=projected(s,0,2,d)[0]/axis)

def radial(t,lam):
    c=m.cos(t)**2
    return (2*c-lam*(1-c))/(2*(c+lam*(1-c))**2.5)

def compute():
    point=[]
    for i in range(1,91):
        s=i/100
        lam=1-s*s
        row=measure(s)
        check_close(row['ratio'],2*lam**1.5)
        check_close(row['angle'],m.degrees(m.atan(m.sqrt(2/lam))))
        check_close(row['product'],4*m.sqrt(2))
        check_close(row['transverse'],m.sqrt(2*lam)/3*((2+lam)/(3*lam))**2.5)
        check_close(row['doubling'],1/16)
        f0=projected(s,0)[0]
        for j in range(91):
            t=m.radians(j)
            check_close(projected(s,t)[0]/f0,radial(t,lam))
        if i in (10,50,80):point.append(row)
    require(projected(0,.3)==(0,0),'zero response')
    # A distinct angular curve keeps the same product and doubling.
    t=m.atan(m.sqrt(2/.75))
    test=lambda a:radial(a,.75)*(1+m.sin(2*a)**2)
    check_close(test(t),0)
    check_close(-test(0)/test(m.pi/2)*m.tan(t)**3,4*m.sqrt(2))
    require(abs(test(m.pi/4)-radial(m.pi/4,.75))>.1,'nonunique')
    finite=[measure(.5,d) for d in (.1,.05,.025,.0125)]
    errors=[abs(a['product']/(4*m.sqrt(2))-1) for a in finite]
    require(errors[0]>.01 and 3.9<errors[-2]/errors[-1]<4.1,'size correction')
    return dict(point=point,offsets=[.1,.05,.025,.0125],finite=finite,
                relative_errors=errors,other_45=test(m.pi/4),reference_45=radial(m.pi/4,.75))

def probe(d):
    rows=d['radial']['runs']
    require(len(rows)==8 and all(not row['failure'] and row['minD']>0 for row in rows),'radial')
    v=[]
    for row in rows:
        rec=row['read']['7']
        f=(rec['Yplus']-rec['Yminus'])/row['h']**3
        check_close(f,rec['scaled'],1.e-16)
        v.append(f)
    require(abs(v[2]-v[1])<abs(v[1]-v[0]) and v[2]==v[4],'resolution')
    check_close(v[1],-v[5],1.e-15)
    require(v[6]==v[7]==0,'zero controls')
    q=d['radial']['quad'][2]
    require(q['center']==6 and q['n']==512 and abs(v[2]/q['K']-1)<.001,'coefficient')
    require(all(row['failure'] for row in d['radial']['initial']),'excluded runs')
    correction=[]
    for row in d['ordered']['direct']:
        val=(row['plus']['K']-row['minus']['K'])/(-8*m.pi**3*row['delta']**3)
        check_close(val,row['K'])
        if row['n']==256 and row['angle']==0:
            correction.append(val)
    require(len(correction)==3 and 1.03<correction[2]<1.04<correction[1]<correction[0],'order')
    require(abs(d['ordered']['fold']['K'])<2.e-14,'retracing')
    return dict(radial=v,ratio=v[2]/q['K'],halved=v[3]/v[2]/8,ordered=correction)

def main():
    d=json.loads((root/'field_samples.json').read_text())
    res=compute()
    derive=runpy.run_path(str(root/'from_root.py'))['derive']
    for row in res['point']:
        for a in [.3,.6,.87]:
            for val,key in zip(derive(a,row['speed']),['ratio','angle','product','transverse','doubling'],strict=True):
                check_close(val,row[key])
    for label,rows in res.items():
        saved=d['tests'][label]
        if isinstance(rows,list):
            for x,y in zip(rows,saved,strict=True):
                if isinstance(x,dict):
                    for key in x:check_close(x[key],y[key])
                else:check_close(x,y)
        else:check_close(rows,saved)
    p=probe(d)
    for row,key in ((d['radial']['runs'][2]['read']['7'],'Yplus'),
                    (d['ordered']['direct'][8]['plus'],'K')):
        old=row[key]
        row[key]=old+.005
        try:probe(d)
        except ValueError:pass
        else:raise ValueError('damaged reading')
        finally:row[key]=old
    print('PASS | 90 speeds x 91 angles, three ratios, size bias, counterexample and signed probes')
    return res,p

if __name__=='__main__':
    print(main())
