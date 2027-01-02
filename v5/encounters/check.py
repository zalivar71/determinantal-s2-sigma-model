"""Portable audit of diagnostic rows and an independent reduced calculation."""
from pathlib import Path
from math import dist, hypot, sqrt, pi, sin, cos, isclose
import hashlib,json,sys
D=Path(__file__).resolve().parent
def read(name):
    return json.loads((D/(name+'.json')).read_text())
def need(x,reason):
    if not x: raise ValueError(reason)
def close(a,b):
    return isclose(a,b,abs_tol=1e-10,rel_tol=1e-12)
def blocks(times):
    groups=[]
    for t in times:
        if not groups or not close(t-groups[-1][1],.64): groups.append([t,t,1])
        else: groups[-1][1]=t; groups[-1][2]+=1
    return groups
def good(r,w):
    return r['D']>=.05 and r['angle']<=45 and max(r['unit'],r['tilt'])<2e-5 and abs(r['total'][0]/w-1)<=.005
def code(r,h):
    u,v,p=r['lines'],r['flipped'],r['periods']
    if not u or not v or p is None or r['nearby'] or r['ambiguous'] or any(map(any,p)): return '?'
    if len(u)!=len(v) or len(u)!=len(p) or min(x['length'] for x in u+v)<8*h:return '?'
    return 'N'*len(u) if all(x['sign']==1 for x in u+v) else '?'
def R(l):
    return sqrt(hypot(*l['area'])/pi)
def match(a,b,turn=False):
    f=(-1,-1,1) if turn else (1,1,1)
    co=sum(x*y*z for x,y,z in zip(a['area'],b['area'],f))/(hypot(*a['area'])*hypot(*b['area']))
    return dist(a['center'],[x*y for x,y in zip(b['center'],f)])<1 and co>.95 and abs(a['length']/b['length']-1)<.1
def guard(l):
    p=l['path']; need(len(p)>32,'sparse path')
    chords=[dist(x,y) for x,y in zip(p,p[1:]+p[:1])]
    deficit=l['length']-sum(chords)+2e-6*len(p)
    need(deficit>=0,'arc deficit')
    return (max(chords)+deficit)/2+3e-6
def parents(r,s):
    if r['label']!='NN' or s['label']!='N':return False
    a,b=sorted(r['lines'],key=lambda x:-x['center'][1])
    u=s['lines'][0]
    if not (match(a,u) and match(b,u,True)) or (match(b,u) and match(a,u,True)):return False
    return min(dist(p,q) for p in a['path'] for q in b['path'])>guard(a)+guard(b)
def history(key,n):
    d=read(key+'-'+str(n));c=d['cfg'];rows=d['rows'];w=rows[0]['total'][0]
    need(c['n']==n and close(c['h']*n,c['L']) and c['a']==.6 and c['sample']==.64,'setup')
    series={}
    for i,r in enumerate(rows):
        need(close(r['t'],.64*i),'missing sample')
        if not good(r,w):
            need(i==len(rows)-1,'record after cutoff')
            break
        r['label']=code(r,c['h']);series[r['t']]=r
    return series
def ladder():
    stats={}
    for k,target in [('O2',[18.56,38.4,32]),('O3',[37.76,38.4,2]),('O4',[36.48,39.04,5]),('medium',[37.76,42.24,8]),('compact',[33.28,42.24,15])]:
        ns=(200,240) if k=='O2' else (240,288)
        a,b=[history(k,n) for n in ns]
        pairs=[(t,x,b[t])for t,x in a.items() if t in b and x['label']==b[t]['label']=='N']
        ts=[t for t,x,y in pairs if match(x['lines'][0],y['lines'][0]) and abs(R(x['lines'][0])/R(y['lines'][0])-1)<.1]
        need(blocks(ts)==[target],(k,blocks(ts)))
        print(k,blocks(ts),'radius at 38.40',*(round(R(h[38.4]['lines'][0]),4)for h in (a,b)))
        stats[k]=[a,b,ts]
        if k in ('compact','O4'):
            controls=[history('control' if k=='compact' else 'reference',n)for n in ns]
            two=blocks([t for t in a if t in b and all(t in c and parents(h[t],c[t])for h,c in zip((a,b),controls))])
            need(two==([[19.2,32.,21]] if k=='compact' else [[18.56,30.72,20]]),(k,two))
            for h in (a,b):
                need((.8*hypot(*h[0]['total'][1:4])-h[0]['total'][0]>0)==(k=='compact'),'initial sign')
                print(' matched parents',two,'min D',round(min(r['D']for r in h.values()),5),'change W12 %',round(100*(h[ts[-1]]['W12']/h[ts[0]]['W12']-1),3))
    for x,y in zip(stats['O4'][:2],stats['medium'][:2]):
        need(2.1<R(y[38.4]['lines'][0])-R(x[38.4]['lines'][0])<2.3,'setting')
    h=history('depth',240);record=read('depth')
    need(max(h)==33.28 and [x['t'] for x in record]==list(h),'depth end')
    two=blocks([x['t'] for x in record if x['paired'] and x['resolved'] and h[x['t']]['label']=='NN'])
    need(two==[[31.36,32.,2],[33.28,33.28,1]] and not any(x['alone']for x in record),'depth rejected')
    print('Third encounter incomplete',two)
def responses():
    p=read('pulse29')['results']
    for n in (240,288):
        need(.147<p[f'{n}-four']['2']['value'][2]<.154 and abs(p[f'{n}-bg']['2']['value'][2])<1e-5,'axial shift')
    d=read('placement')['data']
    for n in (240,288):
        for key in ('A','B','C','turn'):
            q=[v['center'][1] for v in d[f'{n}-o3'][key]['signal'] if v['pol']==2]
            need(len(q)==6 and all({'A':.006,'B':.043,'C':.046,'turn':.046}[key]<y*(-1 if key=='turn' else 1)<.062 for y in q),'side response')
    d=read('release29')
    for k in (16,19):
        for order in (2,4):
            pair=sorted([r for r in d['final'] if r['d']==order and r['k']==k],key=lambda r:r['n'])
            need([r['n']for r in pair]==[240,288],'release grids')
            gaps=[r['profile'][0]-r['profile'][1] for r in pair]
            need(all(close(z,r['gap']) and z>0 and max(r['line'])<0 for z,r in zip(gaps,pair)),'opposite ordering')
            need(min(gaps)<=2*abs(gaps[1]-gaps[0]),'convergence veto')
            print('Response',k,order,gaps,'fails grid test')
def linked():
    for n in (128,160):
        d=read(f'linked-{n}');f=d['frames']
        need(d['Ng']==n and d['L']==48 and d['a']==.6 and f[0]['t']==0 and f[-1]['t']==100,'linked setup')
        need(all(0<y['t']-x['t']<=5.001 for x,y in zip(f,f[1:])),'cadence')
        need(min(r['D_min_interframe']for r in f)==d['D_min_all']>=.05 and max(r['theta_max_interframe_deg']for r in f)==d['theta_max_all']<=45,'interval diagnostics')
        need(all(abs(r['W_tot']/d['W0']-1-r['dW_rel'])<1e-6 or abs(r['W_tot']/d['W0']-1+r['dW_rel'])<1e-6 for r in f),'work')
        err=max(abs(r['H_whitehead']-3) for r in f)
        need(err<.0002 and max(r['dW_rel'] for r in f)==d['dW_max']<.005,'sampled diagnostics')
        print('Linked',n,len(f),'max H error',round(err,6),'Pz change %',round(100*(f[-1]['Pz_tot']/f[0]['Pz_tot']-1),4))
    kicks=read('kick')
    for k,d in kicks.items():
        need(d['Ng']==80 and d['T']==8 and d['D_min_all']>=.05 and d['th_max_all']<=45 and d['dW_rel_max']<=.005,'different setup')
        changes=[d[m][-1]-d[m][0] for m in ['dXW','dXC','dXL','dXR_core']]
        need([v>0 for v in changes]==[True,k!='X_eps',True,True],'response signs')
        print(k,changes,'inner impulse ratio',round(d['dPin1'][-1]/d['dPin1'][0],4))
def composition():
    table=read('studies/s756')['rows']
    def apply(u,c,j):
        # s,t,u from the signed null directions of each of the two vertices
        s=2/9;t=-(j+2*sqrt(7))/9;v=-s-t
        return [-2*t*v*x+2*s*s*y*sum(a*b for a,b in zip(u,c)) for x,y in zip(c,u)]
    for row in table:
        A,B,C=[[cos(x),sin(x)]for x in (0,row['th'],row['ph'])]
        for (u,v),ref in zip([(A,B),(B,A)],row['main']):
            z=apply(v,apply(u,C,8),12)
            need(close(hypot(*z)**2,ref['out']),('composition',hypot(*z)**2,ref['out']))
    for i in range(725,1106):
        h=read('studies/index')[str(i)]['reference']
        need(hashlib.sha256((D/f'studies/s{i}.json').read_bytes()).hexdigest()==h,i)
    print('Independent composition and 381 archived numeric digests')
def controls():
    d=read('line-link')
    f=d['frames']
    need(len(f)==21 and d['D_min_all']>.28 and d['th_max_all']<37 and d['dW_max_rel']<.00002,'linked history')
    need(all(r['t']==5*i and r['n_macro']==2 and r['n_tiny']==r['n_ambiguous']==0 and abs(r['Lk_NS']+3)<.001 for i,r in enumerate(f)),'link estimates')
    retained=f[-1]['W_core_local']/f[0]['W_core_local']
    need(.8473<retained<.8475,'moving window')
    print('Moving window retention',retained)
    limits=read('limits')
    failed={k:v['first_fail_t']for k,v in limits.items()if v['first_fail_t']!=None}
    need(failed=={'79-doublet-2':51.168,'80-champ-4':152.56},'controls')
    for k,t in failed.items():
        valid=[x for x in limits[k]['frames'] if x['t']<t]
        need(all(x['theta_max_interframe_deg']<=45 and x['D_min_interframe']>=.05 and x['dW_rel']<=.005 for x in valid),'control prefix')
        print('Last accepted sample',k,valid[-1]['t'],'cutoff',t)
    for i,rec in enumerate(read('layers')['slope']):
        a=[rec['pairs'][k][-1]['bands'] for k in ('59-60','60-62','62-64','64-66')]
        need([r['2']['co']>r['12']['co'] for r in a]==[True,False,False,False],'phase order')
        need([r['2']['co']>r['2']['blank']for r in a]==[True,True,False,False],'empty control')
        need(all(r['12']['co']>r['12']['blank']for r in a),'shell')
        print('Phase relative to blank',i,[round(r['2']['co']-r['2']['blank'],5)for r in a])
    q=read('phase-trials')
    angles=[q[k]['theta_max']for k in ('att_a','att_b','rep_a','rep_b')]
    need(min(angles)>65 and len(q['wave'])==4 and len(q['fine_wave'])==2 and all(r['theta_max']>45 for r in q['wave']+q['fine_wave']),'phase gates')
    for k,key in [('att','inphase_total'),('rep','antiphase_total')]:
        ts=q['t_series']
        vals=[(x+y)/2 for x,y in zip(q[k+'_a']['dP_series'],q[k+'_b']['dP_series'])]
        slopes=[]
        for start in [20,20.96,22]:
            rows=[(t,x) for t,x in zip(ts,vals) if t>=start]
            m=sum(t for t,x in rows)/len(rows)
            slopes.append(sum((t-m)*x for t,x in rows)/sum((t-m)**2 for t,x in rows))
        need(abs(slopes[0]-q[key]['slope_F'])<.000002 and (slopes[0]>0)==(k=='rep') and slopes[-1]<0,'fit sensitivity')
        need(q[key]['dP_causal_cyc']>0,'cycle signs')
        print('Outside angle limit',key,slopes)
def viewer():
    raw=(D/'viewer.html').read_text().split('id="series">',1)[1].split('</script>',1)[0]
    table=json.loads(raw)
    need(set(table)==set('compact O4 medium O3 O2 depth'.split()),'viewer choices')
    for k,grids in table.items():
        need(len(grids)==(1 if k=='depth'else 2),'grid count')
        for n,panel in grids.items():
            src=read(k+'-'+n);h=src['cfg']['h']
            for row,drawn in zip(src['rows'],panel,strict=True):
                need(drawn['t']==row['t'] and drawn['D']==row['D'] and drawn['angle']==row['angle'] and drawn['near']==row['nearby'],'viewer diagnostics')
                need(drawn['paths']==[x['path'] for x in row['lines'] or []],'vertex provenance')
                if not drawn['near'] and not drawn['uncertain']:
                    need(code(row,h)=='N'*len(drawn['paths']),'ambiguous display')
    print('PASS viewer vertices')
def negatives():
    d=read('compact-240');r=d['rows'][-1];w=d['rows'][0]['total'][0]
    need(good(r,w) and code(r,.4)=='N','positive control')
    for k,value in [('D',.04999),('angle',45.01),('tilt',.00002),('unit',.00002),('total',[w*1.006])]:
        need(not good(dict(r,**{k:value}),w),'missed '+k)
    for k,value in [('nearby',True),('ambiguous',True),('periods',[[1,0,0]]),('flipped',[])]:
        need(code(dict(r,**{k:value}),.4)=='?','missed '+k)
    need(blocks([31.36,32.,33.28])==[[31.36,32.,2],[33.28,33.28,1]],'unresolved gap')
    print('PASS nine altered rows and gap control')

if __name__=='__main__':
    ladder();responses();linked();composition();controls();viewer();negatives()
    print('PASS encounter diagnostic rows. No 3D time stepping.')
