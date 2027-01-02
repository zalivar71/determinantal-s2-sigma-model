"""Recalculate the comparisons from saved measurements. No time evolution."""
import hashlib,itertools,json,math
from pathlib import Path
here=Path(__file__).resolve().parent
def need(test,label):
    if not test:raise ValueError(label)
def read(key):return json.loads((here/key).read_text())
def orbit(w):
    return {''.join(w[(i+(d<0)+d*j)%4] for j in range(4)).translate(str.maketrans('+-',p))
            for p in ('+-','-+') for i in (0,2) for d in (-1,1)}
def index(w):return sum((-1)**i*(1 if s=='+' else -1) for i,s in enumerate(w))**2//4
def stats(p):
    n=p['count']
    need(all(0<=i<n and 0<=j<n and i!=j for i,j,v in p['links']),'edge endpoints')
    return [n,sum(abs(x[2]) for x in p['links']),p['H']]
def graphs(g):
    words=[g['A'+str(i)]['word']for i in range(5)]
    groups=[sorted(orbit(w))for w in words]
    need(sum(map(len,groups))==len(set().union(*groups))==16,'orbit partition')
    result={}
    for k,r in sorted(g.items()):
        c,i=k
        need(r['word']==words[int(i)] and r['a']==dict(Z=0,N=-.4).get(c,.4),k)
        steps=r['steps']
        need(len(steps)==(21 if c=='W' else 19),k)
        rows=[]
        for j,y in enumerate(steps):
            need(abs(y['t']-.4*j)<1e-6 and y['D']>0,k)
            if j==20:
                need(not y['ok'] and y['angle']>45 and 'pair' not in y,'stop')
                continue
            need(y['ok'] and y['angle']<45,k)
            a,b=map(stats,y['pair'])
            if j in (0,18):need(a==b and a[2]==index(r['word']),k)
            if j==0:need(a[:2]==[4,6],k)
            rows.append([a,b])
        end=[[2,0],[3,1],[4,6],[4,6],[2,0]][int(i)]
        if (c=='Z' and i!='3') or (c=='N' and i=='2'):end=[2,0]
        if c=='N' and i=='4':end=[4,6]
        need(rows[18][0][:2]==end,k)
        if end==[4,6]:need(all(a==b and a[:2]==end for a,b in rows),k)
        result[k]=rows
    for c in 'AF':
        l,r=[g[c+i]['start'] for i in '24']
        for k in ('E','W','Q','P','J'):
            need(l[k]==r[k] if k in ('E','W') else math.dist(l[k],r[k])<2e-6,k)
    drift=max(abs(r['rW']-s['rW']) for i,j in ('24','42')for r,s in zip(g['A'+i]['steps'],g['N'+j]['steps'],strict=True))
    need(drift<2e-6,'interchanged radii')
    return dict(words=words,classes=groups,series=result,radius_error=drift)
def pulse(d):
    out={}
    for k,y in d.items():
        need(y['counts']==[[0]*4]*9+[[1]*4]*37,k)
        rows=y['samples']
        need([round(r['t']/.8)for r in rows]==[23,24,25,40,41,42,43,44,45],k)
        x,y=[sum(v[i] for r in window for v in r['points'])/(4*len(window))for i,window in enumerate((rows[:3],rows[3:]))]
        need(.055<abs(x)<.065 and .005<abs(y)<.008 and (x>0)==(k[2]==k[3]) and (y<0)==(k[2]==k[4]),k)
        out[k]=[x,y]
    return out
def inertia(d):
    out={}
    for n,z in d.items():
        s=z['root']
        ratio=s['W3']/s['W1']
        pred=ratio*(3-s['g3'])/(3-s['g1'])
        def trace(x):
            need(x['size']==.0023891 and x['speeds'][-2:]==[.005,-.005],n)
            return sum(x['P'][-2][i][i]-x['P'][-1][i][i] for i in range(3))/.01
        m={p['sp']:trace(p)for p in z['push']}
        out[n]=[ratio,pred,m[3]/m[1]]
        need(abs(ratio-1836.152673426)<.03 and abs(pred-3451)<2 and abs(pred-out[n][2])<5,n)
    return out
def transfer(d):
    out={}
    for n,z in d.items():
        r=z['runs']
        times=[s['t']for s in r['full_DUp']]
        need(len(times)==7 and 44<=times[0]<44.1 and times[-1]==56,n)
        need(all([s['t']for s in a]==times and all(s['D_st']>.05 and s['th_st']<45 for s in a)for a in r.values()),n)
        def contrast(region,i):
            def obs(y):return y['R_loop'] if key=='radius' else y['Q3_noether10']-4*y['W10']/15
            a,b,c,e=[obs(r[region+'_'+p][i])for p in ('DUp','DUm','UDp','UDm')]
            return ((a-b)-(c-e))/4
        out[n]={}
        for key in ('U','radius'):
            a,b,c,full=[[contrast(h,i)for i in range(7)]for h in ('core','collar','ext','full')]
            err=math.dist(full,[sum(x)for x in zip(a,b,c)])/math.hypot(*full)
            need(.048<err<.053 if key=='U' else 1.4<err<1.88,n)
            out[n][key]=err
    return out
def compute():
    d=read('records.json')
    return dict(four=graphs(d['graphs']),pulse=pulse(d['pulse']),inertia=inertia(d['inertia']),transfer=transfer(d['transfer']))
def match(a,b):
    if isinstance(a,dict):return a.keys()==b.keys() and all(match(v,b[k])for k,v in a.items())
    if isinstance(a,list):return len(a)==len(b) and all(match(x,y)for x,y in zip(a,b))
    return math.isclose(a,b,abs_tol=1e-10) if isinstance(a,float) else a==b
if __name__=='__main__':
    data=read('records.json')
    for key in ('records.json','summary.json','index.html','README.md'):
        need(hashlib.sha256((here/key).read_bytes()).hexdigest()==read('checksums.json')[key],key)
    expected=read('summary.json')
    need(match(compute(),expected),'reduction')
    need(json.loads((here/'index.html').read_text().split('id="records">')[1].split('</script>')[0])==expected,'view')
    edges=json.loads((here/'index.html').read_text().split('const EDGES=')[1].splitlines()[0])
    need(edges=={k:[x['pair'][0]['links']for x in r['steps']]for k,r in data['graphs'].items() if k[0] in 'AZN' and k[1] in '24'},'plotted edges')
    data['graphs']['A4']['steps'][-1]['pair'][1]['count']=4
    data['inertia']['384']['push'][0]['P'][-1][0][0]=1
    for f,k in ((graphs,'graphs'),(inertia,'inertia')):
        try:f(data[k])
        except ValueError:continue
        raise ValueError('mutation accepted')
    print('PASS 16 words, five classes, two meshes, pulse, transfer, initial response and negative controls')
