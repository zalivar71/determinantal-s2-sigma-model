"""Recompute the display from disk integrals. Optionally compare a fresh CPU evolution."""
from pathlib import Path
import math,csv,sys,json
root=Path(__file__).resolve().parent
def need(test,why):
    if not test:raise ValueError(why)
def compute():
    runs=json.loads((root/'data.json').read_text())['runs']
    need(len(runs)==12,'inventory')
    for k,z in runs.items():
        rows=z['rows']
        need(z['L']==(161 if z['n']==280 else 115),k)
        need(len(rows)==(41 if k.startswith(('target','free')) else 37),k)
        for t,(time,D,angle,values,poles) in enumerate(rows):
            need(t==time and D>.25 and 0<=angle<45,k)
            if k.startswith('three'):
                need(sorted(x[0]for x in poles)==[-1,1,1] and min(math.hypot(x,y) for _,x,y in poles)>7,k)
                for i,eps in enumerate((.001,.03)):
                    need(abs(values[0][-1][i]-rows[0][3][0][-1][i])<eps,'whole square drift')
    curves={}
    for n in ('200','240','280'):
        series={}
        for k in ('target','free'):
            rows=runs[k+n]['rows']
            for side,j in (('minus',0),('plus',2)):
                def diff(row,i):
                    return row[3][j][i][0]-row[3][1][i][0]
                den=diff(rows[0],3)
                need(den>0,'contrast denominator')
                series[k+side]=[[diff(r,i)/den for i in range(3)] for r in rows]
            a=series[k+'minus']
            if k=='target':
                need(.677<a[18][1]<.680 and .16<a[30][1]<.18 and .012<a[40][1]<.022,'transit')
                need(.23<a[40][2]<.26,'outer disk')
            else:need(.39<a[18][1]<.41 and .015<a[40][1]<.017,'free')
        curves[n]=series
    centre={}
    for n in ('200','240'):
        def delta(k,t):
            rows=runs[k+n]['rows']
            return sum(x[0][0]-y[0][0] for x,y in zip(rows[t][3],rows[0][3]))
        a=[]
        for t,row in enumerate(runs['three'+n]['rows']):
            w,q,b,i=row[3][0][0]
            singles=delta('one',t)
            pairs=delta('two',t)-2*singles
            a.append([w,q,.25+b/i,singles,pairs,w-runs['three'+n]['rows'][0][3][0][0][0]-singles-pairs])
        need(.36<a[12][2]<.363 and a[12][1]>5 and a[36][1]<-1 and a[36][2]>.285,'second rise')
        centre[n]=a
    need(curves['240']['targetminus'][30][0]<0,'inner deficit')
    need(-.216<centre['240'][12][5]<-.212,'triple residual')
    return {'central':centre,'contrast':curves}
def cpu_check(summary,path):
    with open(path) as f: rows=list(csv.DictReader(f))
    need([int(x['t']) for x in rows]==[0,12,24,36],'CPU inventory')
    for row in rows:
        rec=summary['central']['200'][int(row['t'])]
        for i,(k,tol) in enumerate([('W',.0002),('Q',.001),('rate',.00001)]):
            need(abs(float(row[k])-rec[i])<tol,('CPU',row['t'],k))
if __name__=='__main__':
    data=compute()
    cpu_check(data,root/'cpu.csv')
    if len(sys.argv)>1:cpu_check(data,sys.argv[1])
    html=(root/'index.html').read_text()
    need(data==json.loads(html.split('id="records">')[1].split('</script>')[0]),'plot mismatch')
    print('PASS 12 planar histories, three transit grids and four CPU samples')
