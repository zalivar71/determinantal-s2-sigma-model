"""Audit reduced observations. Does not advance a field or certify an index."""
import cmath,hashlib,itertools,json,math
from pathlib import Path
root=Path(__file__).resolve().parent
def need(test,label):
    if not test: raise ValueError(label)
def episodes(values,h):
    return [(g[0][0]*2/5,g[-1][0]*2/5) for yes,group in
            itertools.groupby(enumerate(values),lambda v:v[1]>2*h) if yes and (g:=list(group))]
def reduce(d):
    need(d['dt_sample']==.4 and d['rotor']==.25,'units')
    res={}
    for key,expected in [('long12',[25.2,103.2,178.8,255.6]),('long10',[25.2,102.4,177.2,253.2])]:
        v=d['returns'][key]; rows=v['rows']; h=int(key[-2:])/100
        e=episodes([x[0] for x in rows],h)
        need(len(rows)==721 and [x[0] for x in e]==expected,'ring intervals')
        w=min(x[1] for x in rows)/v['W0']
        need(.7829<w<.7871 and rows[0][0]==0,'work')
        changes=[i*.4 for i in range(1,len(rows)) if rows[i][2]*rows[i-1][2]<0]
        need(len(changes)==2 and abs(changes[1]-164.8)<.01,'axial excess')
        s=d['shells'][key]; c=complex(*s[0][1])
        need([r[0] for r in s]==sorted([*range(0,289,24),128]),'read times')
        points=[]
        for t,full,*u in s[1:]:
            p=cmath.exp(1j*d['rotor']*t)
            need(abs(p*complex(*full)/c-1)<1.3e-5 and len(u)==3,'total vector')
            for x in u:
                co=complex(*x)/c
                lab=(co*p).real
                need(co.real>.323 and (lab>.10 if t<=128 else lab<-.058),'sign')
                points.append(co.real)
        res[key]=dict(episodes=e,Wmin=round(w,6),Qchanges=[round(t,1) for t in changes],min_projection=round(min(points),5))
    for name,diff in [('h12_f0_e5',3.2),('h10_f0_e5',2.4),('h12_f0_e30',10),('h12_f1_e5',1.6)]:
        periods=[]
        for sign in ['+','-']:
            r=d['twins'][name+'_s'+sign+'1']
            e=episodes(r,int(name[1:3])/100)
            need(len(r)==321 and len(e)==2,'pair of returns')
            periods.append(round(e[1][0]-e[0][0],1))
        need(abs(periods[1]-periods[0]-diff)<1e-8,'delay')
        res[name]=periods
    ok='s10_64_even_d6_t128'; pairs=d['pairs']
    need(len(pairs)==8 and [k for k,v in pairs.items() if not v[1]]==[ok],'paired sample')
    for t,cut,w,peak in pairs.values():
        need(.93<peak/w<.98 and ((cut and t<cut[0]<=t+.40001) or (not cut and t==128)),'cutoff')
    late=d['late'];window=[u for u in late if 108<=u[0]<=124]
    need([u[0] for u in window]==[i*2/5 for i in range(270,311)],'window')
    need([next(u[0] for u in late if u[j]) for j in (3,4,5)]==[102.4]*3,'isolated controls')
    maxw=max(max(u[1:3]) for u in window)/pairs[ok][2]
    need(.000063<maxw<.000064,'central share')
    res['central_max']=maxw
    v=d['fixed']
    need(abs(v['gain'][0]/.6-v['fixed_W_floor'][0])<1e-5 and
         abs(v['gain'][0]+.6*v['mu'][0]-v['opposite'][0])<1e-5,'support arithmetic')
    res['reversal_percent']=100*v['opposite'][0]/v['W'][1]
    need(34.68<res['reversal_percent']<34.69,'budget')
    caps=[min(b,(b+a)/2) for a,b in d['spread'].values()]
    need(len(caps)==12 and .476<max(caps)<.477,'spread')
    impulse=[round((a-b)*1e6,2) for n,j,a,b in d['sea']]
    need(impulse==[72.79,-36.32,74.97],'background control')
    res['excess']=impulse
    need(d['earlier']['hash']!=d['sha256']['experiment176'] and
         all(f<10 for w,f in d['earlier']['cases']),'revision')
    last=[]
    for run in d['wide']:
        record=[]
        for x in run['frames']:
            if run['fail']!=None and x['t']>=run['fail']: break
            need(x['D_min']>=.05 and x['th_deg']<=45 and abs(x['W']/run['W0']-1)<2e-5,'guard')
            g=2*x['W']*x['mu_z_link']/(.64*x['Q3_exc']*x['Jz'])
            need(abs(g-x['g_signed_link'])<.00012,'signed ratio')
            record.append(x['t'])
        last.append(record[-1])
    need(last==[40,30] and d['wide'][1]['fail']==39.28,'common window')
    res['last_pair_sample']=min(last)
    q=d['layer']
    need(q['chord']['core_far_exact'] and q['chord']['point_q_error']<8e-17,'layer support')
    u,v=[q[k]['regions'] for k in ('source','reflected')]
    for key in ('W','Q','Px','Py','Pz','Mx','My','Jx','Jy'):
        need(abs(u['full'][key]-v['full'][key])<1e-10,key)
    need(u['full']['Jz']>2700 and v['full']['Jz']<-680 and
         u['full']['mid']>0 and v['full']['mid']>0 and
         abs(u['13.4']['Jz']-v['13.4']['Jz'])<1e-9 and
         u['8']['Q']>0>u['full']['Q'],'whole versus core')
    res['layer_Jz']=[round(r['full']['Jz'],2) for r in (u,v)]
    masks={}
    for n,name,rows in d['transport']:
        need([r[0] for r in rows]==[x/5 for x in range(50,91)],'flux window')
        if name=='rotor':
            need(max(abs(r[3]) for r in rows)<1e-5,'empty field')
            continue
        crossings=[r[0] for prev,r in zip(rows,rows[1:]) if prev[1]<0<=r[1]]
        flux=move=0
        for a,b in zip(rows,rows[1:]):
            flux+=(b[0]-a[0])*(a[3]+b[3])/2
            move+=sum((b[j]+a[j])*(b[j+3]-a[j+3])/2 for j in (4,5,6))
        err=rows[-1][1]-rows[0][1]-flux-move
        need(crossings==[14.8] and 665<flux<666 and -35<move<-33 and abs(err)<.10,'balance')
        masks[name+str(n)]=[round(v,3)for v in [flux,move,err]]
    need(set(masks)=={a+str(n) for a in ('source','reflected')for n in (128,144)} and len(d['transport'])==5,'box pairs')
    res['transport']=masks
    flights={(a,h):r for a,h,r in d['flights']}
    for a in ['source','reflected']:
        coarse,fine=[flights[a,h] for h in (.04,.02)]
        for run in [coarse,fine]:
            need([x[0] for x in run]==list(range(41 if a=='source' else 40)),'flight guard')
            for t,share,j,mu,J,M in run[:40]:
                need(share>.782 and j>0 and mu>0 and M>0 and (J>0 if a=='source' else J<0),'local sign')
        for u,w in zip(coarse[:40],fine[:40],strict=True):
            need(abs(u[2]-w[2])<.011 and abs(u[4]-w[4])<.011,'step difference')
    res['common_flight_end']=39
    c=d['comparisons']
    need([z[0]for z in c['belt']]==[64,80,96,128,160],'meshes')
    for n,j,angle,l,r in c['belt']:
        need(0<angle<20 and j>0 and l[4]<0<r[4],'current signs')
        need(max(abs(l[i]-r[i])for i in range(4))<2e-7,'same integrals')
        need(max(abs(l[3]),abs(r[3]))<3e-8 and max(abs(l[5]),abs(r[5]))<5e-13,'neutrality')
    need([round(z[4],5)for z in (l,r)]==[-.06302,.139],'last current')
    res['current_moments']=[l[4],r[4]]
    n=c['neutral'];cuts=n['cuts']
    need([r[0] for r in cuts]==[0,10,20,30,40] and n['D_min']>0 and n['max_angle_deg']<45,'neutral series')
    need(cuts[0][1]<0<cuts[-1][1] and abs(sum(cuts[-1][1:3])-n['total_end'])<.002,'neutral change')
    res['prepared_difference']=n['energy'][0]-sum(n['energy'][1:])
    need(round(res['prepared_difference'],2)==-74.08 and [round(x,1)for x in cuts[-1][1:3]]==[495.9,-495.9],'endpoints')
    for kind in ('box','ball'):
        for sign,label in [(-1,'unlike'),(1,'like')]:
            rows=c['aperture'][label+'_'+kind]
            need([z[0]for z in rows]==list(range(0,25,2)),'reflection times')
            need(all(abs(x-u)+abs(y+v)<1e-9 for _,x,y,u,v in rows),'reflection')
            need(sign*rows[3][1]>0,'early reading')
    res['aperture_effect']=[c['aperture']['unlike_'+k][11][1]for k in ('box','ball')]
    need([round(x,3)for x in res['aperture_effect']]==[.044,-.309],'late contrast')
    need(round(c['aperture']['unlike_strip'][11][2],2)==20.21,'old angle')
    for side,sgn in [('48',1),('60',-1)]:
        x,y=[dict(c['boundary'][side+'_'+k])[18]for k in ('full','wave')]
        need(sgn*x>0 and abs(1-y/x)<.004,'half-box change')
        res['relative_difference_'+side]=abs(1-y/x)
    return res
def main():
    d=json.loads((root/'observations.json').read_text())
    res=reduce(d)
    html=(root/'index.html').read_text()
    db=json.loads(html.split('id="db">')[1].split('</script>')[0])
    cards=json.loads((root/'passports.json').read_text())
    need(cards==db['cards'] and len(cards)==len({x['code'] for x in cards})==25,'cards')
    need(db['series']==[[round(x[0],3) for x in d['returns'][k]['rows']] for k in ('long12','long10')],'plot')
    catalog=json.loads((root/'forms.json').read_text())
    need(db['forms']==catalog and len(catalog['rows'])==27 and
         sorted(set(q['group'] for q in catalog['rows']))==list(range(6)),'families')
    for card in cards:
        need(card['answer'] in (root/'README.md').read_text() and card['limit'] in (root/'README.md').read_text(),'passport text')
    rows=json.loads((root.parent/'BLIND/transfer/runs.json').read_text())
    need(db['late']==[[r[2:6] for r in rows[f'r{n}_{s}_10']['rows'][-17:]] for s in ('down','up') for n in ('12','15')],'late graph')
    need(all(len(x['medium'])==5 and x['medium'][-1].startswith('Open') for x in cards),'environment fields')
    print(json.dumps(res,indent=1))
    print('PASS reduced observations. No new time evolution.')
if __name__=='__main__':main()
