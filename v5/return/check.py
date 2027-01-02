"""Audit reduced histories. Does not advance a 3D field."""
from pathlib import Path
import math,json,hashlib,statistics
root=Path(__file__).resolve().parent
def read(name):return json.loads((root/(name+'.json')).read_text())
def need(x,name):
    if not x:raise ValueError(name)
def check_events(rows,n):
    need(len(rows)==n and rows[0]==[0]*4,'schedule')
    for prev,row in zip(rows,rows[1:]):
        need(len(row)==4 and 1>=row[0]>=row[1]>=row[2]>=row[3]>=0 and all(x<=y for x,y in zip(prev,row)),'nested events')
def integral(r,j):return math.fsum((b[0]-a[0])*(a[j]+b[j])/2 for a,b in zip(r,r[1:]))
def initial(p,key):
    dx=p['L']/p['n']
    coords=[((i+.5)*dx/7.5)**2 for i in range(p['n']//2)]
    def f(u):
        a=math.exp(-u*u)
        if key=='8C':a+=-.55*math.exp(-((u-1.9)/.60)**2)+.35*math.exp(-((u-3.2)/.60)**2)
        elif key not in ('0','1'):a-=.55*math.exp(-((u-2)/.65)**2)
        return (.55*a)**2
    return 8*dx**3*math.fsum(f(math.sqrt(x+y+z)) for x in coords for y in coords for z in coords)
def compute():
    w=read('windows');paths=read('paths');q=read('comparisons')
    src=read('sources')
    need(hashlib.sha256((root/'weak.py').read_bytes()).hexdigest()==src['weak.py'],'solver')
    out={}
    for k in ('A24','A30','B24','B30'):
        u,c,t=[w[j][k]for j in ('original','cut','trim')]
        for data,start,num in ((u,160,101),(c,0,261),(t,0,331)):
            need(len(data)==num and all(abs(x[0]-start-.8*i)<1e-6 for i,x in enumerate(data)),k)
        for j in c+t:need(0<j[2]<=j[3]<=j[4]<=j[5]<=j[1]+1e-6,k)
        flux=[integral(c,i)for i in range(6,10)]
        err=max(abs(flux[l]-flux[l+1]+c[-1][j]-c[0][j])for l,j in [(0,2),(2,5)])
        need(err<.1 and min(x[10]for x in c)>0,'balance')
        margin=max(c[i][2]-min(x[3]for x in c[:i])-min(x[3]for x in c[i+1:]) for i in range(1,len(c)-1))
        need(margin<0,'budget')
        if k[0]=='A':need(min(flux[:2])>c[0][1]+9.4,'gross')
        def span(s):
            a=[x[5]-x[2]for x in t if s<=x[0]<=s+40]
            return (max(a)-min(a))/statistics.mean(a)
        bands=list(map(span,[72,112,184,224]))
        need(max(bands[2:])<.05 and max(bands[:2])>.05,'trim')
        o=dict(balance=err,flux=flux,margin=margin,stock=[c[0][1],c[0][2],c[-1][2]],bands=bands,
               trim=t[-1][5]/t[0][1],radius=t[-1][8],baseline=u[-1][1]/u[0][1])
        for name,group,method,n in [('original','base','flow',21),('live','cut','flow',53),('fixed','cut','fixed',53)]:
            v=paths[k+group][method]
            need(len(v)==4 and {(x['dt'],x['pitch'])for x in v}=={(i,j)for i in (.2,.4) for j in (.18,.26)},'sampling')
            for x in v:
                check_events(x['events'],n)
                if name=='live':need(x['outer'][1][-1]==0,'14')
            o[name]=[[[min(b),max(b)]for b in zip(*step)]for step in zip(*(x['events']for x in v))]
            if name=='original':
                o['fraction']=[x['events'][-1][1]/x['events'][-1][0]for x in v]
        need(0<o['live'][-1][-1][0] and o['live'][-1][-1][1]<o['fixed'][-1][-1][0],'control')
        out[k]=o
    for p in q['eight'].values():
        need(p['word']=='++--++--' and [r[0]for r in p['counts']]==[0,1.2],'samples')
        for _,*pair in p['counts']:
            for z in pair:
                need(z['count']==8 and len({(i,j)for i,j,h in z['links'] if abs(h)==1})==28,'links')
        need([r['t']for r in p['steps'] if r['ok']]==[0,.4,.8,1.2,1.6,2.] and p['steps'][-1]['D']<.05,'stop')
    out['profiles']={}
    for k,p in q['profiles'].items():
        rows=p['rows']
        need([x[0]for x in rows]==list(range(0,151,5)),'profile')
        m=statistics.mean(x[1] for x in rows if x[0]>=100)
        out['profiles'][k]=[m/rows[0][1],m/initial(p,k) if k in ('0','1','5','8A','8B','8C','8D')else None]
    b=out['profiles']
    need(10<b['5'][0]/b['1'][0]<11 and 4.3<b['5'][1]/b['1'][1]<4.5,'denominator')
    out['stop']=[[x['a'],x['stop']]for x in q['rate']if x['R']==8.5]
    need(len(out['stop'])==9 and max(x[1] for x in out['stop'])==9.5,'rates')
    d={}
    for n,r,m,v,a,b,x,y,g,h,dr,no,de,f in q['contact']:
        need(0<=min(dr,no,de)<=max(dr,no,de)<1e-8,'residual')
        d[n,r,m,v]=[(x,y),(x-g,y-h),(b-a,),(b-a-f,)]
    out['contact']={}
    for r in sorted({i[1]for i in d}):
        rec=[]
        for i in range(4):
            def val(n,v,k='equal'):return d[n,r,k,v][i]
            err=max([math.hypot(*val(n,v,k)) for n in (512,1024)for v in (0,1)for k in ('omit','undo')]+
                    [math.dist(val(n,0),val(n,1)) for n in (512,1024)]+[math.dist(val(512,j),val(1024,j)) for j in (0,1)])
            signal=math.hypot(*val(1024,1))
            rec.append([signal,err,signal>max(1e-7,10*err)])
        out['contact'][str(r)]=rec
    need([r for r,z in out['contact'].items()if all(x[-1]for x in z)]==['0.3'],'equal')
    out['weak']=[]
    for r,n,b,x,y,g,h,early in q['weak']:
        f=math.hypot(x-g,y-h)/math.hypot(x,y)
        need(early<1e-30 and abs(f-7/15)<.002,'weak')
        out['weak'].append(f)
    return out
if __name__=='__main__':
    import runpy
    runpy.run_path(str(root/'relay.py'))['audit']()
    data=compute()
    def close(a,b):
        if isinstance(a,dict):return a.keys()==b.keys() and all(close(a[k],b[k])for k in a)
        if isinstance(a,list):return len(a)==len(b) and all(close(x,y)for x,y in zip(a,b))
        return math.isclose(a,b,abs_tol=1e-12,rel_tol=1e-10) if isinstance(a,float)else a==b
    need(close(data,read('summary')),'reduction')
    need(read('summary')==json.loads((root/'index.html').read_text().split('id="db">')[1].split('</script>')[0]),'viewer')
    for bad in ([[0]*4,[.2,.3,0,0]],[[0]*4,[.2,0,0,0],[.1,0,0,0]]):
        try:check_events(bad,len(bad))
        except ValueError:continue
        raise ValueError('mutation accepted')
    print('PASS 3 clocks, two grids, 15 profile histories, contact controls and viewer')
