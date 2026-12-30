"""Small algebra experiment and independent reading of reduced measurements."""
import json, math
from pathlib import Path
base=Path(__file__).resolve().parent

def need(ok,name):
    if not ok:
        raise ValueError(name)

def read(name):
    return json.loads((base/(name+'.json')).read_text(),parse_constant=lambda bad:fail(bad))

def fail(x):
    raise ValueError(x)

def construct():
    # N=e1, K=e2, U=e3. Columns of the tangent gradient at one site.
    # For p=(p2,p3), invert the 2x2 Legendre map explicitly.
    g=((1.,.5),(.25,-.75),(0.,.5))
    a=.6
    m=1+sum(x*x for x,y in g)
    n=1+sum(y*y for x,y in g)
    j=sum(x*y for x,y in g)
    det=m*n-j*j
    p2=.9
    centre=-p2*j/n
    obs=[]
    for s in (-1,1):
        p3=centre+s*.25
        e=math.sqrt(det+m*p2*p2+2*j*p2*p3+n*p3*p3)
        u,v=(m*p2+j*p3)/e,(j*p2+n*p3)/e
        D=(m-u*u)*(n-v*v)-(j-u*v)**2
        need(D>0 and abs((n*u-j*v)/math.sqrt(D)-p2)<1e-12 and
             abs((m*v-j*u)/math.sqrt(D)-p3)<1e-12,'Legendre inversion')
        obs.append((e-a*p2-math.sqrt(1-a*a),p2-.75,v))
    need(abs(obs[0][0]-obs[1][0])<1e-12 and obs[0][1]==obs[1][1] and obs[0][2]<0<obs[1][2],'hidden motion')
    print('Local construction (w, q, vertical speed)',obs)

def matched(d):
    for n in ('200','240'):
        prep=d['prep'][n]
        need(0<=prep['delta_w']<2e-15 and 0<=prep['delta_q']<5e-16,'density tolerance')
        p=prep['inputs']
        need(p['up']['pi_sha']!=p['down']['pi_sha'] and p['up']['rate']>56 and p['down']['rate']< -56,'separate momenta')
        for side in ('up','down'):
            rows=d['runs'][n+'-'+side]
            need(len(rows)==9 and all(abs(x['t']-.432*i)<1e-7 for i,x in enumerate(rows)),'sample times')
            for i,r in enumerate(rows):
                if i==8 and side=='down':
                    need(not r['ok'] and r['angle']>45,'last down excluded')
                    continue
                need(r['ok'] and r['D']>=.05 and r['angle']<=45 and len(r['views'])==2,'sample domain')
                need(abs(r['total'][0]/rows[0]['total'][0]-1)<.00001,'work')
                if i not in (0,5,6,7):continue
                one=side=='up' and i>=6
                for view in r['views']:
                    signs=view['sign']
                    need(sorted(signs)==([-1,1] if one else [-1,-1,1,1]),'pole counts')
                    links=view['links']
                    need(sorted(x[2] for x in links)==([2] if one else [0,0,1,1]),'link composition')
                    need(sorted(z for a,b,w in links if w for z in [a,b])==list(range(len(signs))) and
                         all(signs[a]!=signs[b] for a,b,w in links),'opposite pairs')
    print('Matched maps: 2+2 to 1+1 versus 2+2, total link 2 at t=3.024 on both grids')

def order(d):
    for n in ['216','240']:
        for k,last in [('XX',6),('XY',5),('YY',4)]:
            seq=d[k+n]
            need(all(a['angle']<=45 and a['D']>=.05 for a in seq),'order domain')
            for r,t,num in [(seq[0],0,10),(seq[-1],40,last+1)]:
                need(r['t']==t and not r['ambiguous'],'order endpoint')
                for side in ('lines','flipped'):
                    ls=r[side]
                    need(len(ls)==num and sum(l['sign']==-1 for l in ls)==4,'order sign')
                    if t:need(sum(l['length']>100 for l in ls)==1 and max(l['length']for l in ls)>300,'large loop')
    print('One long loop and 6, 5, 4 shorter loops at t=40 on both grids')

def five(d):
    for case,stop,first in [('full',41.6,5),('flip',40.96,5),('solo',53.76,1),('base',53.76,4)]:
        rows=d[case]
        last=next((i for i,r in enumerate(rows) if r['D']<.05 or r['angle']>45),len(rows))
        need(last>0 and rows[last-1]['t']==stop and len(rows[0]['lines'])==first,'five cutoff')
        if case=='full':
            for key in ('lines','flipped'):
                need([r['t'] for r in rows[:last] if len(r[key])==1]==[41.6],'single frame')
    print('Five inputs: one valid one-line sample. Reversed control ends at 40.96')

def contrast(d):
    need(d['t_grid']==list(range(45)) and len(d['audits'])==8,'matrix')
    for s,r in d['audits'].items():
        need(r['first_fail_t'] is None and r['strictly_admissible'] and r['D_min_all']>=.05 and r['th_max_all']<=45,'audit')
    q=[d['audits'][s]['Q3_0']['Q3_exc']for s in ('++','+-','-+','--')]
    need(abs(q[1]-2.818131)<1e-6 and abs(q[0]+q[3]-q[1]-q[2])<2e-6,'cut excess')
    need(d['L']-d['d_sep_exact']<2*d['initial']['R_cut'] and d['overlap_max_t0']>.05,'periodic seam')
    for m in ['left','ball10_comov']:
        ys=d['px_series_'+m]
        values=[]
        for start in range(12,29,4):
            ref=d['reported'][f'{start}-{start+16}'][m]
            slopes={k:-math.fsum(i*v[start+8+i] for i in range(-8,9))/408 for k,v in ys.items()}
            a,b,c,e=net=[slopes[k]-slopes['L'+k[0]]-slopes['R'+k[1]] for k in ('++','+-','-+','--')]
            odd=(a-b-c+e)/4
            need(abs(odd-ref['B'])<3e-6 and all(abs(z-ref[k+'_net'])<3e-6 for z,k in zip(net,['PP','PM','MP','MM'])),'slope')
            need(not (a>0 and e>0 and b<0 and c<0),'sign pattern')
            values.append(round(odd,6))
        need(min(values)<0<max(values),'window dependence')
        print(m,values)

def coats(d):
    for tag in ['coat','coat-b']:
        x,y,z=[d[tag][s] for s in ('BARE_H1','COAT_PLUS','COAT_MINUS')]
        need(x['Q3_exc']==y['Q3_exc']==z['Q3_exc'],'matched Q')
        for key in ['mu_z','g_Q']:
            vals=[round(a[key]-x[key],5) for a in (y,z)]
            need((vals[0]*vals[1]<0)==(key=='mu_z' or tag=='coat-b'),'signed shifts')
            print(tag,key,vals)
    for k,t in [('light',30.88),('heavy',10.32)]:
        a,b=d[k+'128'],d[k+'160']
        need(a['sha256']==b['sha256'] and not a['all_admissible'] and a['first_fail_t']==t,'coarse cutoff')
        need(b['first_fail_t'] is None and b['all_admissible'] and b['theta_max_all']<=45 and b['D_min_all']>=.05,'fine interval')
        need(b['history'][-1]['t']==40 and b['dW_max']<5e-7,'coat end')
        print(k,'last common sample',max(r['t'] for r in a['history'] if r['t']<t),'fine H estimate',b['history'][-1]['H_whitehead'])

def birth(d):
    need(len(d)==9 and all(r['audit']['first_fail_t'] is None and r['audit']['strict_admissible_all'] for r in d.values()),'nine runs')
    for h in ('25','20'):
        runs=[d['T1_'+k+'_H'+h]['rows'] for k in ('BOTH','LEFT_ONLY','RIGHT_ONLY','POCK_SHELL_ONLY')]
        def residual(i):
            a,b,c,e=[x[i]['q'] for x in runs]
            return a-b-c+e
        need(abs(residual(0))<.01 and residual(22)>160,'early contrast')
        need(all(not v[0]['r'] and not v[-1]['r'] and v[-1]['t']==100 for v in runs),'first and final')
        late=[i for i,x in enumerate(runs[0]) if x['r'] and all(not v[i]['r'] for v in runs[1:]) and i>33]
        need(late==[34,35,36,41] and all(abs(v[i]['t']-i)<.03 for i in late for v in runs) and all(residual(i)<0 for i in late),'late contrast')
        print('h=0.'+h,'pair-only samples after 33',[(runs[0][i]['t'],round(residual(i),3)) for i in late])

def splice():
    d=read('planes')
    q=d['q3_per_plane']
    for case,(n,k) in zip(('near_seam','reverse_arcs','long_x'),((200,54),(200,46),(240,54))):
        test=d['controls'][case]
        need([test['nx'],test['shift']]==[n,k],'period')
        for label in ('++','+-','-+','--'):
            keep=[]
            for side,s in enumerate(label):
                need(len(q[s])==128,'plane count')
                for i,x in enumerate(q[s]):
                    location=i-63.5+(-k if side==0 else k)
                    if (-n/2<=location<0 if side==0 else 0<=location<n/2):
                        keep.append(x)
            excess=math.fsum(keep)
            need(abs(excess-test['fp64'][label])<1e-8,'splice')
            if label=='+-':
                need(abs(excess-(0 if n==240 else 2.838127))<1e-6,'arc dependence')
                print(case,'mixed excess in independent input',round(excess,7))

def main():
    splice()
    construct()
    for test in (matched,order,five,contrast,coats,birth):
        test(read(test.__name__))
    names=read('catalog')['rows']
    paths=read('paths')
    need(len(names)==27 and len(paths)==23,'gallery size')
    for card in names:
        need((base/card['link']).is_file(),'reference')
        if card['status']=='Recorded':
            need(len(paths[card['key']])==card['count'],'display count')
    for group in paths.values():
        for curve in group:
            need(len(curve)>5 and max(math.dist(x,y) for x,y in zip(curve,curve[1:]+curve[:1]))<12,'display seam')
    need([len(paths['T'+str(t)]) for t in (0,29,32,37,48)]==[3,2,2,2,3],'three-line history')
    extra=read('limits')
    need(extra['side']['strictly_admissible'] and [extra['side'][s] for s in ('loops_0','loops_end')]==[4,3],'side trial')
    need(extra['K12']['first_fail_t']==.4 and abs(extra['K10']['samples'][-1]['H_whitehead']-10.00641)<.0001,'knot bounds')
    for name in ['limits','paths','catalog','matched','order','five','coats','contrast','birth']:
        need((base/(name+'.json')).read_text().strip() in (base/'index.html').read_text(),name+' display copy')
    for test,change in [(matched,lambda d:d['runs']['240-down'][7]['views'][0]['links'].clear()),
                        (order,lambda d:d['YY216'][-1]['lines'].pop()),
                        (five,lambda d:d['full'][-2].update(D=0)),
                        (contrast,lambda d:d['px_series_left']['++'].__setitem__(12,9999)),
                        (coats,lambda d:d['coat']['COAT_PLUS'].update(g_Q=10)),
                        (birth,lambda d:d['T1_LEFT_ONLY_H20']['rows'][35].update(r=[1]))]:
        x=read(test.__name__)
        change(x)
        try:test(x)
        except ValueError:continue
        raise ValueError('mutation accepted '+test.__name__)
    print('PASS diversity, six rejected changes. Reduced records only.')
if __name__=='__main__':main()
