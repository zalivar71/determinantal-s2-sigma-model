"""Recompute finite-window comparisons from the supplied scalar trajectories."""
from pathlib import Path
import math, json, sys
root=Path(__file__).resolve().parent
def read(k):return json.loads((root/(k+'.json')).read_text())
def need(ok,key):
    if not ok: raise ValueError(key)
def error(v,w):
    den=math.hypot(*w)
    need(den>1e-12,'unresolved reference')
    return math.hypot(*(x-y for x,y in zip(v,w,strict=True)))/den
def mixed(f):
    seq=[f(o,s) for o in ('DU','UD') for s in (1,-1)]
    return [((a-b)-(c-d))/4 for a,b,c,d in zip(*seq,strict=True)]
def values(v):
    ref=v['7']
    v['sum']=[sum(row) for row in zip(*(v[i] for i in '124'),strict=True)]
    return {i:error(x,ref) for i,x in v.items()}
def order(d):
    r=d['runs']
    need(d['meta']['bands_z']==[34,40,44,50] and d['meta']['a0']==.25 and len(r)==13,'preparation')
    for k,s in r.items():
        need([x['t'] for x in s]==[round(j*(2.016 if k.startswith('g2') else 2),3) for j in range(26)]+[52],k)
        need(s[0]['n_north']==0 and s[0]['max_N3']<1,k)
        need(all(x['D_st']>.05 and x['th_st']<45 for x in s),k)
        need(all((x['n_north']==0 if 'emp' in k else x['n_north']>0) for x in s[4:]),k)
    out={}
    for g in ('g1','g2'):
        pool=[s for k,s in r.items() if k.startswith(g) and 'emp' not in k]
        need(len(pool)==(6 if g=='g1' else 5),g)
        a,b=[r[g+'_m2_'+o][-1] for o in ('DU','UD')]
        need(abs(r[g+'_DU'][0]['W']/r[g+'_UD'][0]['W']-1)<1e-8,'matched work')
        out[g]=dict(minimum=min(x['n_north']for s in pool for x in s[4:]),
                    radius=r[g+'_DU'][-1]['R_loop']/r[g+'_UD'][-1]['R_loop']-1,
                    shape=a['Rx']/a['Ry']-b['Rx']/b['Ry'])
    return out
def probe(d):
    r=d['runs']
    need(len(r)==22 and d['meta']['bands_z']==[24,30,34,40] and d['meta']['a0']==.25,'probe')
    def one(name,o,s,k):
        rows=r[name+'_'+o+('p' if s>0 else 'm')]
        need([x['t'] for x in rows]==list(range(32,57,2)) and all(x['D_st']>.05 and x['th_st']<45 for x in rows),name)
        return [x['Q3_noether10']-4*x['W10']/15 if k=='U' else x[k] for x in rows if x['t']>=44]
    out={}
    for k in ('U','R_loop','W10','Pz10','Q3_noether10'):
        v={i:mixed(lambda o,s:one(name,o,s,k)) for i,name in zip('1247',('core','collar','ext','full'))}
        v['1+2']=[a+b for a,b in zip(v['1'],v['2'],strict=True)]
        out[k]=values(v)
    return out
def radius(rows,stride):
    pairs=[(r[-1],r[-2]) for r in rows[-7::stride]]
    need(all(a[0]<b[0] for a,b in zip(pairs,pairs[1:])) and pairs[0][0]<=37 and pairs[-1][0]>=40,'path support')
    return [next(y+(v-y)*(z-x)/(u-x) for (x,y),(u,v) in zip(pairs,pairs[1:]) if x<=z<=u) for z in range(37,41)]
def axis(d):
    out={}
    paths=[]
    for h in ('axis20','axis15'):
        a=d[h]
        need(len(a)==(44 if h=='axis20' else 32),h)
        for k,r in a.items():
            need(r['limits'][0]>=.05 and r['limits'][1]>math.sqrt(.5),k)
            need([x[0] for x in r['rows']]==list(range(32,57)) and all(x[4:6]==[1,1] for x in r['rows']),k)
        def one(i,o,s,key):
            rows=a[f'0_{i}_{o}_{s*350:+04d}']['rows']
            if key.startswith('R'):return radius(rows,int(key[1]))
            return [x[3]-4*x[1]/15 if key=='U' else x[{'W':1,'Pz':2,'Q3':3}[key]] for x in rows if x[0]>=44]
        out[h]={}
        for key in ('R1','R2','U','W','Pz','Q3'):
            v={i:mixed(lambda o,s:one(i,o,s,key)) for i in '1234567'}
            if key=='R1':paths.append(v['7'])
            out[h][key]=values(v)
    out['mesh']=error(paths[1],paths[0])
    for key in ('R1','R2','U','W','Pz','Q3'):
        good={i for i in '1234567' if max(out[h][key][i] for h in d)<=.1}
        need(good==({'3','7'} if key.startswith('R') else {'7'}),key)
    return out
def compute():
    return dict(order=order(read('order')),probe=probe(read('probe')),axial=axis(read('axial')))
def main():
    d=compute()
    expect=read('summary')
    def compare(x,y):
        if isinstance(x,dict):return x.keys()==y.keys() and all(compare(x[k],y[k]) for k in x)
        return math.isclose(x,y,abs_tol=1e-10,rel_tol=1e-9)
    need(compare(d,expect),'changed result')
    page=(root/'index.html').read_text()
    need(json.loads(page.split('id="records">')[1].split('</script>')[0])==expect,'viewer')
    for key,f in [('order',order),('probe',probe),('axial',axis)]:
        bad=read(key)
        if key=='order':bad['runs']['g2_DU'][5]['n_north']=0
        if key=='probe':bad['runs']['ext_UDm'].pop()
        if key=='axial':bad['axis15']['0_1_DU_+350']['rows'][-1][-1]=0
        try:f(bad)
        except ValueError:continue
        raise ValueError('missed malformed '+key)
    print('PASS 13 launches, 22 probe histories, 76 axial branches and three negative controls. Saved observations only.')
if __name__=='__main__':main()
