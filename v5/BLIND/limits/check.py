"""Small independent reductions. No external imports."""
import json,copy,math
from pathlib import Path
base=Path(__file__).resolve().parent
def need(test,s):
 if not test:raise ValueError(s)
def read(n):return json.loads((base/(n+'.json')).read_text())
def check(w,r):
 for name,v in w['pair'].items():
  def disp(s):
   rows=v[s]['frames']
   need([a['t'] for a in rows]==[0,.8,1.6,2.4,3.2]+([4.] if name.startswith(('CN80','CO80')) else []),'samples')
   for a in rows:
    need(a['admissible'] and a['t']<v[s]['first_fail_t'] and a['D_min_seg']>=.05 and a['th_pk_seg']<=45 and a['w_min_seg']>=-1e-9,'cut')
    need(abs(a['B']['P_z']-a['A']['P_z']-2*a['P_rel_z'])<1e-9,'split')
   return [(rows[4]['B'][k]-rows[4]['A'][k]-rows[0]['B'][k]+rows[0]['A'][k])/scale for k,scale in zip(('z_p4','z_w','P_z'),(1,1,2))]
  same=disp('PP')
  if 'MM'in v:need(max(abs(a-b) for a,b in zip(same,disp('MM')))<1.e-8,'double reversal')
  p,z,y=[a-b for a,b in zip(disp('PM'),same)]
  need((.586<p<.592 and -.0013<z<-.0007 and -8.30<y<-7.70) if name.startswith('CN') else (.262<p<.263 and .0007<z<.0009 and .95<y<.96),'contrast')
  if name.startswith(('CN80','CO80')):
   def sign(s):
    l,r=v[s]['input'];return l['m']*l['sigma']*r['m']*r['sigma']
   need(sign('PM')==-sign('PP'),'relative sign')
   def read4(s):
    d=v[s]['frames'][5]
    return [d['B'][key]-d['A'][key]for key in ['z_p4','z_w']]+[d['P_rel_z']]
   a,b,c=[sign('PP')*(x-y) for x,y in zip(read4('PP'),read4('PM'))]
   need((.884<a<.886 and -.0081<b<-.0080 and -24.76<c<-24.75) if name.startswith('CN') else (-.617<a<-.616 and -.0022<b<-.0021 and -1.42<c<-1.41),'signed contrast')
 for trial in w['phase'].values():
  for k,l,h in [('N',.932,.938),('W',.664,.666)]:
   z=trial[k]['0']
   need(trial['t']==12 and l<z['shift']/z['angle']<h,'phase')
 for _,p,q in w['fixed'].values():
  need(q['position']['xyz'][2]<p['position']['xyz'][2] and q['workpos']['xyz'][2]>p['workpos']['xyz'][2],'markers')
 for q in w['late'].values():
  p,m,z=q['work_changes']
  need(abs((p+m)/2-z-q['even_change'])<1.e-10 and -.044<q['even_change']<-.042 and .75<q['dJ']<.79,'window')
 for name,v in w['sections'].items():
  n={'A28':4,'SUB':0,'GENTLE':2}[name.split('-')[0].split('_')[0]]
  need(v['minD']>.05 and v['theta']<=45 and len(v['lines'])==len(v['other_diag'])==n and all(z['sign']==1 for z in v['lines']+v['other_diag']),'two subdivisions')
  need(sorted(z['k'] for z in v['zones'])==sorted([-1,1]*(n//2)),'degree')
 need(len(r)==6,'controls')
 for name,v in r.items():
  need(v['initial']['limited']==0 and v['lower']>-.77 and v['max_drift']<1e-5,'limits')
  prev=0;events=[]
  for j,(t,l,x,h,y) in enumerate(v['states']):
   need(abs(j*v['dt']-t)<1e-8 and l==x==-h==-y and l in (0,-1),'two sections')
   if l!=prev:
    for side in (-1,1):
     for direction in (0,1):events.append((t,side,direction,-side*(l-prev)))
   prev=l
  got=[]
  for t,s,q,edges in v['events']:
   need(len(edges)==1 and edges[0][0]==3,'axis')
   got.append((t,s,q,edges[0][2]))
  need(events==got and v['states'][-1][0]==12 and prev==0,'chronology')
  if 'SGL'in name:need(not events,'one input')
  else:need(len(events)==8 and 8.6<=events[0][0]<=8.7 and 10.4<=events[-1][0]<=10.55,'bracket')
def disk(g):
 # Use the other diagonal of every quadrilateral.
 def dot(a,b):return sum(x*y for x,y in zip(a,b))
 def tri(a,b,c):
  x,y,z=a;u,v,w=b;p,q,h=c
  return 2*math.atan2(x*(v*h-w*q)+y*(w*p-u*h)+z*(u*q-v*p),1+dot(a,b)+dot(b,c)+dot(a,c))
 def unit(a):
  t=math.sqrt(dot(a,a))
  need(abs(t-1)<2e-6,'unit')
  return tuple(x/t for x in a)
 g=[[unit(v)for v in row]for row in g]
 areas=[]
 for r,s in zip(g,g[1:]):
  for a,b,c,d in zip(r,s,s[1:],r[1:]):
   e=tuple(map(sum,zip(a,b,c,d)))
   need(min(dot(e,v)for v in (a,b,c,d))>1.e-8,'hemisphere')
   areas.append(tri(a,b,d)+tri(d,b,c))
 edge=[r[0]for r in g]+g[-1][1:]+[r[-1]for r in g[-2::-1]]+g[0][-2::-1]
 gap=1.;az=0.
 for a,b in zip(edge,edge[1:]):
  u,v=complex(*a[:2]),complex(*b[:2]);d=v-u
  gap=min(gap,abs(u+d*max(0.,min(1.,-(u/d).real))) if d else abs(u))
  q=v*u.conjugate();az+=math.atan2(q.imag,q.real)
 need(gap>1e-7,'rim')
 s=math.fsum(areas)/math.tau
 def degree(k):
  q=(s+math.fsum(tri((0,0,k),b,a)for a,b in zip(edge,edge[1:]))/math.tau)/2
  need(abs(q-round(q))<1e-7,'integer')
  return round(q)
 n,h=degree(-1),degree(1)
 need(abs(az/math.tau-n+h)<1e-7,'winding')
 return n,h,s,gap
def disks():
 data=read('disks')
 need(len(data)==9,'planes')
 for name,v in data.items():
  g=v['grid'];m=len(g)
  for key,f in [('left',[r[:m+1]for r in g]),('right',[r[m:]for r in g]),('both',g)]:
   t=v['sections'][key];n,h,s,d=disk(f)
   need((n,h,n-h)==(t['north'],t['south'],t['winding']) and abs(s-t['area_over_tau'])<1e-8 and abs(n+h-s-t['boundary_term'])<1e-8 and abs(d-t['projected_margin'])<1e-8,'coverage')
   need(disk(f[::-1])[:2]==(-n,-h) and disk([[(a,b,-c)for a,b,c in r]for r in f])[:2]==(-h,-n),'reflections')
 for p in (.24,.49,.51,.63,.75,.9,.98):
  m=math.pi
  q=disk([[(math.cos(t),math.sin(t)*math.cos(a),math.sin(t)*math.sin(a))for a in [p*m*(i/20-1)for i in range(41)]]for t in [m*j/18 for j in range(19)]])
  need(q[0]==q[1]==int(p>.5) and abs(q[2]-2*p)<1e-8,'chart')
 print('PASS 27 disk readings, 54 reflections and 7 two-pole controls')

def windows():
 grids=read('apertures')
 need(len(grids)==4,'windows')
 for key,rows in grids.items():
  need(len(rows)==13,'duration')
  for i,q in enumerate(rows):
   n,h,s,g=disk(q['field'])
   need(abs(q['t']-.4*i)<1e-8 and (n,h)==(q['north'],q['south']) and abs(s-q['area_over_tau'])<1e-8 and abs(n+h-s-q['boundary_term'])<1e-8 and abs(g-q['projected_margin'])<1e-8,'aperture')
   if key.endswith('7.0') or i==0:need((n,h)==(2,-1),'wide')
  if key.endswith('5.5'):need((n,h)==(0,-1),'small')
 z=read('cutoffs')
 times=[v['first_fail_t']for v in z.values()]
 need(len(times)==10 and times.count(0)==3 and max(times)==3.35 and sum(v['outer']==0 for v in z.values())==5 and all(v['t_adm_end']<v['first_fail_t']<v['T']==16 for v in z.values()),'cutoffs')
 need(z['radial55half']['dt']*2==z['radial55']['dt'] and z['radial55half']['first_fail_t']==z['radial55']['first_fail_t'],'half step')
 print('PASS 52 moving disks and 10 exclusions')
def main():
 windows()
 disks()
 w,r=read('windows'),read('crossings')
 check(w,r)
 for path,bad in [(('pair','CN64_d132','PP','first_fail_t'),3.2),(('phase','fine','N','0','shift'),0),(('sections','SUB','lines'),[0]),(('late','80','even_change'),0),(('GENTLE-64-0-1','events',0,3,0,0),2),(('GENTLE-96-0-1','states',180,1),0)]:
  a,b=copy.deepcopy((w,r));d=a if path[0]in a else b
  for k in path[:-1]:d=d[k]
  d[path[-1]]=bad
  try:check(a,b)
  except ValueError:continue
  raise ValueError(path)
 print('PASS 6 crossing histories, 7 section records, 5 pair contrasts, phase, markers, budgets and 6 rejected changes')
if __name__=='__main__':main()
