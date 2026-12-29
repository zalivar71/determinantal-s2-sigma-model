"""Recompute comparisons on saved samples, plus the continuum point kernel."""
import math as m
import json
from pathlib import Path

def need(ok,key):
    if not ok:
        raise ValueError(key)

def force(z,v):
    h=sum(x*y for x,y in zip(z,v))
    w=sum(x*x for x in v)
    y=[(1-w)*x+h*u for x,u in zip(z,v)]
    q=sum(x*t for x,t in zip(z,y))
    g=.6/(1-.6**2)
    return [-g*g/(4*m.pi)*(6*h*q**-2.5*u+(3*w*q**-2.5-15*h*h*q**-3.5)*t) for u,t in zip(v,y)]

def close(a,b,tol=1.e-12):
    return len(a)==len(b) and all(abs(x-y)<=tol for x,y in zip(a,b))

def audit(d):
    summary={}
    for k,target in [('1',[.01683,.04650,.14973,.91339,.99694,.96203,.98146,.98829,.08638]),
                     ('3',[.02228,.05810,.21356,.56200,.99442,.94467,.98974,.99424,.09554])]:
        state=d['states'][k]
        series=state['series']
        for kind,run in series.items():
            n=49 if kind=='main' else 22 if kind.startswith('hold') else 13
            rows=run['rows']
            need([x['j'] for x in rows]==list(range(n)),kind)
            need(all(a['W']>0 and a['D']>0 and 0<=a['W12']<=a['W'] and a['E']>=0 for a in rows),kind)
        base=series['main']['rows']
        x=base[0]
        results=[base[j]['E'] for j in (4,12,48)]
        results.extend([x['W12']/x['W'],min(a['W12']/x['W12'] for a in base[:13]),base[-1]['W12']/x['W12']])
        for kind in ['small','big']:
            y=series[kind]['rows']
            need(y[0]['W']!=x['W'],'budget')
            results.append((y[12]['rms']-base[12]['rms'])/(y[0]['rms']-x['rms']))
        for kind in ['hold_wide','hold_half']:
            rows=series[kind]['rows'][10:]
            need([(a['origin'],a['j']-a['origin']) for a in rows]==[(s,t) for t in (4,8,12) for s in range(6,10)],'phases')
            err=max(a['later'] for a in rows)
            need(0<err<.1,'future')
            if kind=='hold_wide':
                results.append(err)
        need(close(results,target,1.e-5),('comparison',k,results))
        need(next(j for j in range(1,13) if base[4*j]['E']>.1)=={'1':8,'3':6}[k],'first crossing')
        for kind in ['half','fine','wide']:
            need(abs(series[kind]['rows'][12]['E']-base[12]['E'])<.00011,kind)
        tilt=series['hold_tilt']['rows'][12]['E']
        need(abs(tilt-state['linear']['t0'][2])<.00002 and series['weak']['rows'][12]['E']>.26,'orders')
        summary[k]=results
    for nt in [32,64]:
        rows=[a for a in d['flux']['rows'] if a['nt']==nt]
        need([a['chi'] for a in rows]==[-1,0,1],'harmonic')
        for a in rows:
            need(close([a['fx'],a['fy']],[a['chi']*x for x in [1.92879914467e-5,2.63623548712e-5]]),'flux')
    v=[0,0,.5]
    offsets={'side':[2,0,0],'axis':[0,0,2],'other':[2,0,1],'zero':[2,0,m.sqrt(1.5)]}
    need([a['place'] for a in d['static']['rows']]==list(offsets),'positions')
    for a in d['static']['rows']:
        z=offsets[a['place']]
        f=force(z,v)
        need(close(f,a['F']) and a['last']<a['middle']<a['first'],'kernel')
        need(close(force([-2*x for x in z],v),[-x/16 for x in f]),'parity and degree')
        need(close(force(z,[0]*3),[0]*3),'stationary')
        # Independent third differences of the retarded kernel.
        import itertools
        def green(t):
            h=sum(x*u for x,u in zip(t,v))
            disc=h*h+.75*sum(x*x for x in t)
            delay=(h+m.sqrt(disc))/.75
            return 1/(4*m.pi*(.75*delay-h))
        for step in [.02,.01]:
            est=[]
            for i in range(3):
                terms=[]
                for l,r,k in itertools.product([-1,1],repeat=3):
                    t=[x+step*((l+r)*u+k*(i==j)) for j,(x,u) in enumerate(zip(z,v))]
                    terms.append(l*r*k*green(t))
                est.append(-(.6/.64)**2*m.fsum(terms)/(2*step)**3)
            need(m.dist(est,f)/m.hypot(*f)<1.3*step**2+1.e-6,'difference stencil')
        # Trace in coordinates with v parallel to the last axis.
        trace=0
        for i,weight in enumerate([1,1,.75]):
            plus=z.copy()
            minus=z.copy()
            plus[i]+=1.e-4
            minus[i]-=1.e-4
            trace+=weight*(force(plus,v)[i]-force(minus,v)[i])/2.e-4
        need(abs(trace)<1.e-8 and abs(trace-a['trace'])<1.e-11,'trace')
    for key,expected in [('50',[False,True,True,True,True]),('51',[True,True,False,False])]:
        runs=d['batches'][key]['runs']
        need(len(runs)==len(expected),'batch')
        for ix,ok in enumerate(expected,1):
            run=runs[key+'.'+str(ix)]
            clean=not run['stopped'] and not run['flags']
            rows=run['rows']
            need(clean==ok==all(a['admissible'] for a in rows),'admission')
            need(all(a['D_min']>=.05 and a['theta_max_deg']<45 and a['f_nyq']<.001 for a in rows)==ok,'sample screens')
    rows=d['batches']['50']['runs']['50.2']['rows']
    need(len(rows)==44 and all(a['H_pm']==0 for a in rows),'mixed')
    selected=[a for a in rows if 19.19<a['t']<21.61]
    need(close([a['t'] for a in selected],[19.2,20,20.8,21.6],1.e-6),'window')
    need([a['n_closed_loops'] for a in selected]==[0,2,3,0] and sum(a['n_closed_loops'] for a in rows)==5,'counts')
    for a,signs in zip(selected[1:3],[[1,-1],[-1,1,1]]):
        need(a['loop_polarities']==signs and a['Lk_matrix']==[[0]*len(signs) for _ in signs],'link')
    need(min(selected[2]['loop_arc_lengths'])==8.16,'scale')
    return summary

def reference(data):
    import itertools
    gram=json.loads(Path(__file__).with_name('modes.json').read_text())
    for k in ('1','3'):
        state=data['states'][k]
        cfg=state['series']['main']['settings']
        T=cfg['T']
        a=cfg['rot']
        b=m.sqrt(1-a*a)
        n=cfg['n']
        need(n==64 and a==.96 and cfg['L']==64,'grid')
        stencil=(4/5,-1/5,4/105,-1/280)
        k2=[(2*sum(c*m.sin(2*m.pi*i*j/n) for j,c in enumerate(stencil,1)))**2 for i in range(33)]
        modes=[]
        for row,ix in zip(gram[k],itertools.combinations_with_replacement(range(33),3),strict=True):
            need(tuple(row[:3])==ix,'spectral order')
            p,q,r=row[3:]
            need(p>=0 and q>=0 and r*r<=p*q+1.e-19,'Gram matrix')
            modes.append((m.sqrt(a*a+b*b*sum(k2[i] for i in ix)),p,q,r))
        need(abs(m.fsum(p+q for _,p,q,r in modes)-1)<1.e-13,'normalization')
        def error(s,t):
            top=[]
            bot=[]
            for w,p,q,r in modes:
                def norm(x,y):
                    u=b*y/w
                    v=-w*y/b
                    return (x*x+v*v)*p+(u*u+x*x)*q+2*x*(u+v)*r
                x,y=m.cos(w*s),m.sin(w*s)
                bot.append(norm(x,y))
                top.append(norm(m.cos(w*t)-x,m.sin(w*t)-y))
            return m.sqrt(m.fsum(top)/m.fsum(bot))
        vals=[error(0,T*j) for j in (1,2,3,12)]+[error(T*j/4,T*(j+12)/4) for j in range(6,10)]
        need(close(vals,state['linear']['t0']+state['linear']['post'],1.e-11),('linear',k,vals))
        print('PASS | m',k,'linear errors',*[round(x,7) for x in vals])


def main():
    data=json.loads(Path(__file__).with_name('returns.json').read_text())
    reference(data)
    for k,x in audit(data).items():
        print('m',k,'T,3T,12T,initial share,minimum,retained,small,big,future',*[round(t,6) for t in x])
    for route,key in [(data['static']['rows'][0]['F'],0),(data['states']['1']['series']['main']['rows'][12],'E'),
                      (data['batches']['50']['runs']['50.2']['rows'][25],'n_closed_loops')]:
        old=route[key]
        route[key]=old+1
        try:
            audit(data)
        except ValueError:
            pass
        else:
            raise RuntimeError('damaged record accepted')
        finally:
            route[key]=old
    print('PASS | full-state samples, feedback kernel, loop records and 3 negative controls')
if __name__=='__main__':
    main()
