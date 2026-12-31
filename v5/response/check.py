"""Portable remeasurement of the two cuts, the force proxy and first lost interval."""
import hashlib, json, math, sys
from pathlib import Path
base=Path(__file__).resolve().parent
def need(test,label):
    if not test: raise ValueError(label)
def read(file):
    return json.loads((base/file).read_bytes())
def norm(x): return math.sqrt(math.fsum(q*q for q in x))
def diff(a,b): return [x-y for x,y in zip(a,b,strict=True)]
def screen(r,start,end):
    need([v['t'] for v in r]==list(range(start,end+1)),'time grid')
    need(all(v['D_st']>.05 and v['th_st']<45 and abs(v['W']/r[0]['W']-1)<.005 for v in r),'outside interval')
def mirror(d):
    r=d['runs']
    need(len(r)==12 and d['meta']['D_pre']>.05 and d['meta']['th_pre']<45,'parent')
    for row in r.values(): screen(row,24,48)
    curves={}
    for k in ('sham','inR8','outR8','inR12','outR12'):
        curves[k]=[a['Pz8']-b['Pz8'] for a,b in zip(r[k+'_pp'],r[k+'_pm'],strict=True)]
    y=curves['sham']
    errors={}
    for cut in ('8','12'):
        u=curves['outR'+cut]
        need(u==[-v for v in curves['inR'+cut]],'reflection')
        errors[cut]=round(100*norm(diff(y,u))/norm(y),4)
    need(3.60<errors['8']<3.62 and .67<errors['12']<.69,'response shape')
    return dict(lines={k:[round(v,7) for v in vs] for k,vs in curves.items()},
                error_pct=errors,empty=[q['W8'] for q in r['empty_p2p']])
def cuts(r):
    need(len(r)==96 and all(len(x)==37 and all(len(y)==6 for y in x) for x in r.values()),'restart grid')
    masks=['10','14','18','14w','14p']
    scores={m:[0,0] for m in masks}
    for h in (12,15):
        for j,signs in enumerate(((1,-1,-1,1),(1,-1,1,-1))):
            for obs in range(6):
                def channel(mode):
                    rows=[r[f'l{h}_{mode}_{s}'] for s in ('pp','mp','pm','mm')]
                    return [math.fsum(a*b[obs] for a,b in zip(signs,group))/4 for group in zip(*rows)]
                p,f=channel('parent'),channel('full')
                for m in masks:
                    u,v=channel('i'+m),channel('e'+m)
                    ratios=[norm(diff(p,f))/norm(p),norm(diff(u,f))/norm(f),norm(v)/norm(f),
                            norm([x+y-z for x,y,z in zip(u,v,f)])/norm(f)]
                    scores[m][j]+=int(max(ratios)<=1/3 and sum(p)*sum(f)>0 and sum(u)*sum(f)>0)
    need(scores=={'10':[0,0],'14':[12,0],'18':[12,9],'14w':[5,0],'14p':[2,0]},'cut controls')
    return scores
def pair(d):
    out={}
    for n in ('160','192'):
        for sep in (18,20,22):
            p,m=[d[n][f'g{n}_d{sep}_{t}'] for t in ('PP','PM')]
            for r in (p,m):screen(r,0,24)
            def delta(k):return (p[-1][k]-m[-1][k])-(p[0][k]-m[0][k])
            impulse=delta('Px_R')
            need(impulse<0,'contrast')
            out[n+'_'+str(sep)]=[round(impulse,7),round(100*(delta('I_x0')-delta('I_xH'))/impulse,4)]
    return out
def winding(d):
    r=d['budget']
    need([v['t'] for v in r]==[i/2 for i in range(115)] and d['t']==list(range(57)),'trace time')
    need(next(v['t'] for v in r if v['D_st']<=.05 or v['th_st']>=45 or abs(v['dW'])>=.005)==57,'first breach')
    w=d['weights']
    need(len(w)==256 and all(v['vcap']==v['wlow']==0 for v in r),'tracer controls')
    out={}
    for c in (3.8,4.0,4.2,4.4):
        ids=[]
        for i in range(256):
            z=[complex(x[i],y[i]) for x,y in zip(d['rho'],d['Z'],strict=True)]
            need(len(z)==57,'samples')
            if max(map(abs,z))>12:continue
            u=[a-c for a in z]
            angle=math.fsum(math.atan2(q.imag,q.real) for q in (b*a.conjugate() for a,b in zip(u,u[1:])))
            need(abs(angle)<2*math.tau,'two turns')
            if abs(angle)>=math.tau:ids.append(i)
        out[str(c)]=[len(ids),round(100*sum(w[i] for i in ids)/sum(w),3)]
    need(out['4.2'][0]==15,'one-turn count')
    return out
def reverse(r):
    x,y=r['256'],r['272']
    need(len(x)==len(y)==81 and [a[3:] for a in x]==[a[3:] for a in y],'box control')
    for a in (x,y):
        need(next(v[0] for v in a if v[1]<=.05 or v[2]>=45)==50.4,'reverse cutoff')
    return [x[-2][0],x[-1][0]]
def run():
    return dict(sr=mirror(read('mirror.json')),axial=cuts(read('axial.json')),pairs=pair(read('pairs.json')),
                turns=winding(read('turns.json')),reverse=reverse(read('reverse.json')))
def main():
    report=run()
    need(report==read('result.json'),'record drift')
    html=(base/'index.html').read_text()
    need(json.loads(html.split('id="records">')[1].split('</script>')[0])==report,'viewer drift')
    for file in ('axial','mirror','pairs','turns','reverse','source-digests'):
        need(hashlib.sha256((base/(file+'.json')).read_bytes()).hexdigest()==read('inputs.json')[file],'input drift')
    for f,fn,key in [('mirror',mirror,'runs'),('axial',cuts,'l12_full_mp'),('turns',winding,'budget'),('reverse',reverse,'272'),('pairs',pair,'160')]:
        d=read(f+'.json')
        if f=='mirror':d[key]['inR8_pm'][3]['Pz8']+=1
        elif f=='pairs':d[key]['g160_d18_PP'][2]['th_st']=50
        else:d[key].pop()
        try:fn(d)
        except (ValueError,StopIteration):continue
        raise ValueError('accepted alteration '+f)
    print('PASS 5 response audits and 5 rejected mutations. Archived diagnostics only.')
if __name__=='__main__':main()
