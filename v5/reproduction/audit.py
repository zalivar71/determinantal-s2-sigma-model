"""Standard library checks of supplied summaries. No field evolution."""
from pathlib import Path
from fractions import Fraction
import hashlib, json, math, sys, subprocess, shutil
BASE=Path(__file__).resolve().parent
def read(name):return json.loads((BASE/name).read_text())
def need(ok,msg):
    if not ok:raise ValueError(msg)
def bounds():
    refs=read('enclosures.json')
    for k,item in refs.items():
        need(hashlib.sha256((BASE/(k+'.cpp')).read_bytes()).hexdigest()==item['sha256'],'interval source')
        need(item['D_lower']>.6 and all(hi>lo for lo,hi in item['bounds']),'enclosures')
    f=lambda x:Fraction(str(x))
    (w,p),(u,r)=[item['bounds'][:2] for item in (refs['pulse'],refs['trial'])]
    lo=f(w[0])/f(p[1]);hi=f(u[1])/f(r[0])
    need(0<2*f(r[1])<f(p[0]) and 0<hi<lo,'split test')
    need(16*f(w[1])**2<15*f(p[0])**2,'sublinear pulse cost')
    return dict(trial_max=float(hi),pulse_min=float(lo),margin=float(lo-hi))

def windows(raw):
    pairs=['PP','PM','MP','MM']
    need(set(raw)==set(pairs+['LP','LM','RP','RM']),'missing control')
    for tag,d in raw.items():
        i,j=(d['sL'],d['sR'])
        sign={'M':-1,'P':1}
        need((i,j)==((sign[tag[1]],0) if tag[0]=='L' else (0,sign[tag[1]]) if tag[0]=='R' else (sign[tag[0]],sign[tag[1]])),'branch')
        need([d[k] for k in ('Ng','L','h','a','dt','T')]==[160,64,.4,.6,.04,44] and abs(d['d_sep']-23.2)<1e-10,'geometry')
        need(d['all_admissible'] and d['first_fail_t'] is None and d['D_min_all']>=.05 and
             d['theta_max_all']<=45 and d['dW_max']<=.005,'recorded guards')
        need(abs(d['Q3_exc_0']-55*(i+j))<1e-4 and abs(d['W0']-294.06951*(abs(i)+abs(j)))<.001,'initial totals')
        need([x['t'] for x in d['series']]==list(range(0,45,2)),'clock')
    result={}
    for region in ('halfL','ball8'):
        rows=[]
        for t in range(12,29,4):
            F={}
            for tag,d in raw.items():
                sample=[(x['t']-t-8,x['Px_'+region]) for x in d['series'] if t<=x['t']<=t+16]
                F[tag]=-math.fsum(x*y for x,y in sample)/sum(x*x for x,y in sample)
                need(abs(F[tag]-d['win_fits'][f'{t}-{t+16}']['F_'+region])<5.1e-9,'OLS')
            net={k:F[k]-F['L'+k[0]]-F['R'+k[1]] for k in pairs}
            B=(net['PP']-net['PM']-net['MP']+net['MM'])/4
            rows.append(dict(start=t,end=t+16,net=net,B=B))
        result[region]=rows
    return result

def main():
    old=read('../diversity/matched.json')['prep']
    samples=read('preparations.json')
    need([d['n'] for d in samples]==[200,240],'meshes')
    for d in samples:
        ref=old[str(d['n'])]
        need(d['initial_map']==ref['initial_map'] and d['differing_cells']==ref['differing_cells'],'map')
        need(d['D']>=.05 and d['angle']<=45 and max(d['delta_w'],d['delta_q'])<1e-9,'pointwise')
        for tag in ('up','down'):
            a=d['inputs'][tag];b=ref['inputs'][tag]
            need(a['pi_sha']==b['pi_sha'] and abs(a['rate']-b['rate'])<1e-8 and abs(a['Q']+40)<1e-8,'momentum')
    raw=read('response.json')
    results=windows(raw)
    need(results==read('windows.json'),'window table')
    need(all(max(row['net'].values())<0 for rows in results.values() for row in rows),'residual signs')
    need(results['halfL'][-1]['B']<0<results['ball8'][-1]['B'],'region dependence')
    for key in ('t','Px_halfL','Px_ball8'):
        changed=json.loads(json.dumps(raw))
        changed['MP']['series'][14][key]+=1
        try:windows(changed)
        except ValueError:continue
        raise ValueError('mutation accepted')
    print('PASS stored hashes, inequalities and slopes. No new evolution.',bounds())
def atlas(dest):
    main()
    for folder in ('encounters','diversity'):
        subprocess.run([sys.executable,'-IBS','-O',str(BASE.parent/folder/'check.py')],check=True)
    # Copy the complete local link targets to keep the offline atlas navigable.
    shutil.copytree(BASE.parent,dest/'edition/v5')
    print('Audited offline viewer',dest/'edition/v5/diversity/index.html')
