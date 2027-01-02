"""Reconstruct local measurements. Only the standard library and the included reduced records are used."""
from pathlib import Path
import itertools, math, json, hashlib, sys
D=Path(__file__).resolve().parent
def read(k):return json.loads((D/'records'/(k+'.json')).read_text())
out={'O5':{},'return':{},'axial':{},'column':{}}
def need(test,why):
 if not test:raise ValueError(why)
def load(p):
 b=p.read_bytes()
 out['sources'][str(p.relative_to(A if p.is_relative_to(A) else root))]=hashlib.sha256(b).hexdigest()
 return json.loads(gzip.decompress(b) if p.suffix=='.gz' else b)
def total(vs): return tuple(map(sum,zip(*vs)))
def distance(a,b):return math.dist(a,b)/math.hypot(*a)
def areas(r,n):
 links={}; lengths=[]; vectors=[]
 for i,j,k,axis,w,pole in r['oriented_edges']:
  b=(i,j,k);a=tuple(x-(d==axis) for d,x in enumerate(b))
  if w<0:a,b=b,a
  need(a not in links and abs(w)==1 and min(a+b)>0 and max(a+b)<n-1,(a,b))
  links[a]=(b,pole)
 need(set(links)=={b for b,_ in links.values()},'junction')
 while links:
  start=a=next(iter(links));s=links[a][1];v=[0]*3;m=0
  while True:
   b,p=links.pop(a);need(p==s,'pole');m+=1
   for l in range(3):v[l]+=a[l-2]*b[l-1]-a[l-1]*b[l-2]
   a=b
   if a==start:break
  lengths.append((m,s));vectors.append(tuple(x*(112/n)**2/2 for x in v))
 need(sorted(lengths)==sorted((x['n_edges'],x['s']) for x in r['all_cycles']) and len(lengths)==r['n_all_cycles'],'cycle inventory')
 return vectors
for n in (256,272):
 rec=out['O5'][n]={};allareas={}
 for k in ('base','solo435','flip435','full435'):
  raw=read(f'o5s_{k}_{n}')
  ok=[];edges=allareas[k]={};bad=None;stages=[]
  for r in raw:
   t=r['t']
   if r['D_stage_min']<=.05 or r['th_stage_max']>=45 or abs(r['W']/raw[0]['W']-1)>.005:
    bad=[t,r['th_stage_max']];break
   ok.append(r)
   if not stages or stages[-1][1]!=r['n_all_cycles']:stages.append([t,r['n_all_cycles']])
   if r.get('oriented_edges'):edges[t]=areas(r,n)
  rec[k]=dict(stages=stages,last=ok[-1]['t'],first_stop=bad,edges_checked=len(edges),
    minD=min(r['D_stage_min'] for r in ok),max_angle=max(r['th_stage_max'] for r in ok),
    relW=max(abs(r['W']/ok[0]['W']-1) for r in ok))
 need([v for t,v in stages]==[5,3,2,1],'sequence')
 t=stages[-1][0];u=max(x for x in edges if x<t);prev=edges[u];a,=edges[t]
 need(len(prev)==2 and rec['flip435']['last']<t,'controls')
 ratios=[]
 for x,vs in edges.items():
  if x<t:continue
  current,=vs
  b,=allareas['base'][x];c,=allareas['solo435'][x]
  ratios.append([x,distance(current,total([b,c])),distance(current,b),distance(current,c)])
 rec['comparison']=dict(summary_count=sum(r['t']>=t for r in ok),raw_count=len(ratios),
     adjacent_times=[u,t],adjacent_sum_error=distance(a,total(prev)),adjacent_single_errors=sorted(distance(a,v) for v in prev),
     simultaneous_t_sum_base_solo=ratios)
 need(max(x[1] for x in ratios)<min(min(x[2:]) for x in ratios),'area ordering')
def radius(x,h):
 return max([v[0] for v,c in zip(x['lines'],x['circuits'],strict=True)
     if v[0]>3*h and math.hypot(v[0],v[1]-x['center'])<8 and abs(v[2]-1)<.01 and abs(v[3]-1)<1e-6 and v[4]<math.pi
     and sum(gap>.01 and ang<2.6 and abs(num-v[3])<1e-6 for _,gap,ang,num in c)>=2] or [0])
for n in (12,15):
 rec=out['return'][n]={};signals={}
 for case,sign in [('down',-1),('up',1),('still',0)]:
  d=read(f'a{n}_{case}')
  need(d['sign']==sign and d['h']==n/100 and len(d['rows'])==371,case)
  for i,r in enumerate(d['rows']):
   need(abs(r['t']-.4*i)<1e-6 and r['low'][0]>.05 and r['low'][1]>math.sqrt(.5) and max(r['out'],r['seam'])<.92,case)
  episodes=rec[case]=[]
  for ok,group in itertools.groupby([(r['t'],radius(r,d['h'])) for r in d['rows']],key=lambda x:x[1]>0):
   g=list(group)
   if ok and len(g)>=5:episodes.append([g[0][0],g[-1][0],max(r for t,r in g)])
  signals[case]={int(k):v for k,v in d['signal'].items()}
 rec['first_negative']={}
 for j,R in enumerate([6,8,10,12,16,20,24]):
  z=[(i/10,signals['down'][i][j]-signals['up'][i][j]) for i in range(640,1481,4)]
  need(min(y for x,y in z if x<=96)>0 and z[-1][1]<0 and sum(a[1]*b[1]<0 for a,b in zip(z,z[1:]))==1,R)
  rec['first_negative'][R]=next(x for x,y in z if y<0)
 need(all(len(rec[k])==2 for k in signals),'episodes')
 u,b=rec['up'],rec['down']
 need(u[0][2]>b[0][2] and u[1][2]<b[1][2] and u[1][0]>b[1][0],'held order')
rows=read('probe')
need(len(rows)==56 and sum(r[1]==0 for r in rows)==30 and min(r[2] for r in rows)>0,'closed probe')
d=read('shell')
for sep in [20,26]:
 g=d[f'q3_d{sep}_dq045']
 rec=out['axial'][sep]={}
 for k,series in g.items():
  need(len(series)==21 and series[-1]['t']==36,k)
  need(all(r['th']<45 and r['Dmin']>.05 and (k=='B' or abs(r['W']/series[0]['W']-1)<.005) for r in series),k)
 for k in ('P_R','M_R'):rec[k]=[g[k][i]['Q3_m'] for i in (0,-1)]
 for k in ('PP','MM','PM','MP'):
  z=rec[k]=[]
  for x,l,r,b in zip(g[k],g[k[0]+'_L'],g[k[1]+'_R'],g['B'],strict=True):
   need(x['t']==l['t']==r['t']==b['t'],'time')
   z.append([x['t'],x['Px_m']-l['Px_m']-r['Px_m']+b['Px_m'],x['xW_m']/x['W_m']-r['xW_m']/r['W_m'],x['I_cl']])
 need(max(v[-1][1] for v in [rec['PP'],rec['MM']])<0<min(rec[k][-1][1] for k in ['PM','MP']),'shell impulse')
 need(all(a*b<0 for a,b in (rec['P_R'],rec['M_R'])),'local sign')
for tag,g in read('column').items():
 rec=out['column'][tag]={}
 for k in ['PP','MM','PM','MP']:
  v=g[k]
  need(len(v)==21 and all(r['t']==i*.5 and r['th']<45 and r['Dmin']>.05 and abs(r['W']/v[0]['W']-1)<.005 for i,r in enumerate(v)),'column validity')
  dp=[r['Px_R']-v[0]['Px_R'] for r in v]
  rec[k]=dict(W=v[0]['W'],initial=v[0]['Px_R'],delta=dp)
  need(all(y*(1 if k[0]==k[1] else -1)>0 for y in dp[1:14]),'early column signs')
 need(rec['PP']['W']>1.5*rec['PM']['W'],'different budgets')
need(len(out['column'])==8 and out['column']['a0_128_d14']['PM']['delta'][-1]>0,'late reversal')
s=read('survey');h=s['histories']
codes=[c['code']for c in json.loads((D.parent/'lineage/passports.json').read_text())]
need([c[0]for c in s['cards']]==codes[:17] and codes[17:]==['O1','W4','R2','RT','W8','X2','CT','CR'],'passports')
need(len(s['designs'])==26 and len({a[0]for _,group in s['designs'] for a in group})==39,'designs')
need(len(h)==len({r['id'] for r in h})==91,'histories')
for k,target in [('ever',[34,29,28]),('post12',[5,5,81])]:
 need([sum(r['tests'][k] is x for r in h)for x in (True,False,None)]==target,k)
for r in h:
 need(r['diagnostic']==3 and r['tests']['today'] is r['tests']['autonomous'] is None,'unassigned')
 if 'times' in r:
  pre,t,last=r['times']
  need(math.isclose(last-t,1.6) and r['cut'] is None,'reference')
  for key,start in [('post12',t),('cross12',pre)]:
   need(any(a<=start and b>=last for a,b in r['periods']) is r['tests'][key],key)
import cmath
def shape(d):
 def deriv(z):
  x=y=0j
  for i in range(10):
   u=2*i+1;w=(-1)**i*math.exp(-math.pi*(i+.5)**2)
   x+=w*cmath.sin(u*z);y+=w*u*cmath.cos(u*z)
  return y/x
 z=math.pi*d/64
 return math.pi/64*(deriv(z)-deriv(z+.5j*math.pi)).real
out['geometry']={}
for tag,g in read('column').items():
 for k in ('PP','MM','PM','MP'):
  rows=g[k];r=out['column'][tag][k]
  need(all(u['Qtop_R']*rows[0]['Qtop_R']>0 for u in rows),'window sign')
  r['slope']=sum(rows[i]['t']*r['delta'][i] for i in range(5))/sum(u['t']**2 for u in rows[:5])
for family in ('a0','a25'):
 def slopes(n,d):return [out['column'][f'{family}_{n}_d{d}'][k]['slope'] for k in ('PP','MM','PM','MP')]
 y=[(a+b-c-d)/4 for a,b,c,d in [slopes(128,r) for r in (10,14,18)]]
 def fit(x):
  c=sum(a*b for a,b in zip(x,y))/sum(a*a for a in x)
  return [c,max(abs(c*a/b-1) for a,b in zip(x,y)),max(abs((y[1]/x[1])*a/b-1) for a,b in zip(x,y))]
 torus=fit([shape(r)for r in (10,14,18)])
 grid=max(abs(a/b-1) for a,b in zip(slopes(96,14),slopes(128,14)))
 need(torus[1]<.023 and grid<.008,'sample shape')
 out['geometry'][family]=dict(mean=y,torus=torus,inverse_distance=fit([1/r for r in (10,14,18)]),inverse_square=fit([1/r**2 for r in (10,14,18)]),grid_difference=grid)
def residence(z):
 grids=[z[k]['rows'] for k in ('long12','long10')]
 for rows in grids:
  need(len(rows)==721 and all(abs(r[0]-i*.4)<1e-8 and 0<=r[3]<=r[4]<=r[5]<=r[2] for i,r in enumerate(rows)),'samples')
 normal=[max(r[2]for r in grid)for grid in grids]
 speed=sum(r[-1][1] for r in grids)/576
 need(0<speed<1,'track speed')
 def sample(i,k):
  need(0<=i<=720 and 0<=k<=2,'sample index')
  t=.4*i
  radius=[10,14,18][k]+max(abs(grid[i][1]-speed*t)for grid in grids)
  mass=min(grid[i][k+3]/w for grid,w in zip(grids,normal))-.01
  return t,radius,mass
 result={}
 for start,stop,width,nodes,amount in z['tests']:
  hits=[sample(*r)for r in nodes]
  bound=width-1
  need(start<=hits[0][0] and hits[-1][0]<=stop and
       hits[0][1]+(hits[0][0]-start)*(1+speed)<bound and
       hits[-1][1]+(stop-hits[-1][0])*(1+speed)<bound,'ends')
  need(min(z[tag]['L'] for tag in ('long12','long10'))>(1+speed)*(stop-start)+2*max(h[1]for h in hits),'seam')
  for (t,u,_),(t1,v,_) in zip(hits,hits[1:]):
   gap=t1-t
   need(gap>0,'time order')
   # Interpolate squared distances to the two ball centres.
   b=gap*(2*(u+v)+(1-speed**2)*gap)
   c=b+v**2-u**2
   s=min(1,max(0,c/(2*b)))
   need(u**2+c*s-b*s*s<bound**2,'gap protection')
  value=1-math.fsum(1-hit[2]for hit in hits)
  need(value>0 and abs(value-amount)<1e-9,'fraction')
  result[(start,stop,width)]=value
 need(.5433<result[24,144,28]<.5434 and .5174<result[0,288,48]<.5175,'retention')
 return result
residence(read('residence'))
record=read('diagnostic')
controls=record['earlier']
def endpoint(k):
 (a,l),(b,r),(_,end)=record['brackets'][k]
 t=(record['common_end']-a)/(b-a)
 need(0<=t<=1,'position interpolation')
 return [x+t*(y-x) for x,y in zip(l,r)],end
for n in (12,15):
 u,s1=endpoint(f'a{n}_up');d,s2=endpoint(f'a{n}_down')
 need(len(u)==len(d)==14 and all(i<j for i,j in zip(s2,s1)),'same time')
 need(all((i>j)==(n==15 and m%7==6) for m,(i,j) in enumerate(zip(d,u))),'common position')
af=record['followup']['sp214f_af_coulomb']
need(len(af)==4,'modulated records')
for trial,g in af.items():
 for key in ('PP','MM','PM','MP'):
  rows=g[key]
  need(abs(rows[0]['Px_R'])<1e-10 and all(abs(r['W']/rows[0]['W']-1)<3e-9 and r['th']<45 and r['Dmin']>.05 for r in rows),'follow-up balance')
  slope=sum(x['t']*x['Px_R'] for x in rows[:5])/sum(x['t']**2 for x in rows[:5])
  sign=1 if key[0]==key[1] else -1
  need(sign*slope>12 and sign*rows[4]['dxN3_R']>0 and rows[4]['t']==2,'modulated signs')
cell=record['followup']['sp215b_iso_foam']
for k,stop in [('hopf_mod_128',13.5),('hopf_str_128',3.25),('wave_str_128',5.25),('wave_mod_128',None)]:
 v=cell[k]
 need(next((x['t']for x in v if x['Dmin']<=.05 or x['th']>=45 or abs(x['W']/v[0]['W']-1)>.005),None)==stop,'first excluded cell sample')

need(len(controls)==20,'censored controls')
for k,g in controls.items():
 if k.startswith('af_'):
  need(next(t for t,w in zip(g['time'],g['W']) if abs(w/g['W'][0]-1)>.005)<=1.5,'balance control')
 elif k.startswith('top_'):need(g['angle'][0]>45,'initial angle')
 else:need(max(abs(w/g['W'][0]-1)for w in g['W'])>.1,'balance')
def compare(a,b):
 if type(a) in (float,int) and type(b) in (float,int):return math.isclose(a,b,abs_tol=1e-10,rel_tol=1e-10)
 if type(a)!=type(b):return False
 if isinstance(a,list):return len(a)==len(b) and all(compare(i,j) for i,j in zip(a,b))
 if isinstance(a,dict):return a.keys()==b.keys() and all(compare(a[k],b[k])for k in a)
 return a==b
payload=json.dumps(out,allow_nan=False,indent=1)
if sys.argv[1:]==['--json']:print(payload)
else:
 need(compare(json.loads(payload),json.loads((D/'result.json').read_text())),'reconstructed numbers')
 for edge in [[0,0,0,2,1,1],[9,9,9,0,1,1]]:
  try:areas({'oriented_edges':[edge]},256)
  except ValueError:pass
  else:raise ValueError('bad edge accepted')
 ui=json.loads((D/'index.html').read_text().split('id="data" type="application/json">')[1].split('</script>')[0])
 result=json.loads(payload)
 need(compare(ui,dict(ret=result['return'],o=result['O5'],ax=result['axial'],col=result['column'],s=s)),'reader mismatch')
 import copy
 z=read('residence')
 for change in ('amount','time','uncovered'):
  q=copy.deepcopy(z)
  if change=='amount':q['tests'][0][-1]+=.01
  elif change=='time':q['long12']['rows'][2][0]=42
  else:q['tests'][0][2]=5
  try:residence(q)
  except ValueError:pass
  else:raise ValueError('bad certificate accepted')
 print('PASS 5.3 | R conditional residence, O5 geometry, E return, axial and extended inputs, survey counts. No field evolution.')
