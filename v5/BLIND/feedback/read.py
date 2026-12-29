"""Read reduced histories and independently check the sign tests."""
from pathlib import Path
import math,json,statistics,copy
from fractions import Fraction as F
def need(test,label):
 if not test:raise ValueError(label)
def load(name):return json.loads(Path(__file__).with_name(name+'.json').read_text())
def close(x,y,tol=1.e-6):need(abs(x-y)<=tol,(x,y))
def theory(d):
 for r in d['s623']['margins']:
  need(r['T']>2 and 2/r['T']<r['beta']<1 and min(r['nu'],r['mu'])>0,'strict margin')
 p=sum(2*F(m*h,8+h) for m,h in zip([1,-2,1],[1,8,27]))
 need(p==F(-74,315),'turns')
 for r in d['s624']['cases'][:2]:
  close(r['arrows'][-1]['im'],math.sin(math.tau*p*r['sign']))
 signed=set()
 for r in d['s627']['grids'][-1]['surface']:
  t=r['tau'];s=t-1;v=2*s*(1-5*s)/t**13
  close(r['J0'],r['j']*v);close(r['Q0'],r['q']*v)
  need(r['dE']>0 and r['gap']<1.e-3,'late work')
  if r['j']*r['q']:
   need(r['dJ']*r['j']>0 and r['dQ']*r['q']>0,'joint signs')
   signed.add((r['j'],r['q'],t))
 need(len(signed)==12,'four signs at three times')
 g=d['s625']['grids'][-1]
 for k in ('C','J'):
  need(g[k]>0,'positive');close(g[k]/g[k+'0'],1.)
 for r in d['s625']['times']:
  if r['axes']=='1,i':
   x=r['x']
   close(2*((x-1)*(5-4*x)-5*r['delta']**6)/x**11,r['slope'])
 z=d['s626'];errs=[];old=[]
 for r,c in zip(z['grids'][-1]['surface'],z['correction']['rows'],strict=True):
  t=r['tau'];s=t-1;v=s*s/t**12;dv=2*s*(1-5*s)/t**13
  close(r['E_lim'],dv*(1+s*s)+2*s*v,1e-12);close(r['J_lim'],dv*r['eta'],1e-12)
  need(r['dE']>0 and r['dJ']*r['eta']>0,'signed return')
  if r['T']==1.e7:
   old.append(max(abs(r[a]-r[b])for a,b in [('dE','E_lim'),('dJ','J_lim')]))
   errs.append(max(abs(r[a]-c[b])for a,b in [('dE','E1'),('dJ','J1')]))
 need(len(old)==6 and sum(e>=3e-4 for e in old)==3 and max(errs)<1e-7,'first failure')
 return [2*abs(math.sin(p*math.tau)),math.sqrt(g['J']/g['C']),max(old),max(errs)]
def shape(d):
 out=[]
 for label,s in d['shape'].items():
  z=d['loop'][label];need(z['initial_hopf_abs']==1 and z['abs_N3_upper']<.95 and z['horizontal_lower']>.31 and z['flat_min_x']>0,'erasure premise')
  h=s['h'];dt=s['dt'];th=math.radians(s['peak']+1e-6);q=th
  speeds=[]
  for c in [.5,.5,1,0]:
   speeds.append(math.hypot(1,math.sqrt(3)*q/h))
   q=th+2*math.asin(c*dt*speeds[-1])
  delta=math.asin(dt*sum(i*j for i,j in zip(speeds,[1,2,2,1]))/6)
  bound=1-3*math.sin(th/2)**2-math.sin(delta/2)**2
  rows=s['rows'];need(len(rows)==25 and rows[-1]['t']==48 and bound>.59 and s['D_frames_min']>.45,'interpolation')
  gap=[complex(r['p']['r']-r['n']['r'],r['p']['z']-r['n']['z']) for r in rows]
  v=(rows[-1]['z']-rows[0]['z'])/48
  close(v,s['speed']);close(128*h/(math.sqrt(.84)+v),s['estimated_backward_return'])
  need(abs(gap[-1])>2*abs(gap[0]) and rows[-1]['W14']<rows[0]['W14'],'expansion')
  out.append([bound,v,abs(gap[0]),abs(gap[-1]),math.degrees(math.atan2(gap[-1].imag,gap[-1].real))])
 return out
def layer(d):
 out=[]
 for name,r in d['layer'].items():
  runs=r['runs']
  if name=='64shared':need(len(set(v['outside'] for v in runs.values()))==1 and len(set(load('excluded')['outside']))==3,'exterior')
  need(len({q['inside'] for q in runs.values()})==1 and all(q['good'] for q in runs.values()),'unequal inside')
  def odd(k):return [(p[k]-m[k])/2 for p,m in zip(runs['+']['h'],runs['-']['h'],strict=True)]
  for q in runs.values():
   for j,z in enumerate(q['h'][:9]):
    close(z['t'],.8*j);need(z['D']>0 and z['angle']<46,'admissibility')
  J=odd('smoothJ');t=odd('torque')
  flux=.8*sum(a*b for a,b in zip(t,[1,4,2,4,2,4,2,4,1]))/3
  gain=J[8]-J[0];need(gain<0 and abs(flux/gain-1)<.035,'stress')
  out.append([gain,flux,odd('J')[8]-odd('J')[0]])
 close(out[0][0],out[1][0])
 return out
def secants(d):
 out=[]
 for names,factor in [(('plus','minus'),2),(('half','base'),.5)]:
  a,b=[{r['t']:r for r in d['three'][n]}for n in names]
  def shift(t):return (a[t]['z_W']-b[t]['z_W'])/factor
  p=(a[0]['P_tot'][2]-b[0]['P_tot'][2])/factor
  out.append([p*(t-s)/(shift(t)-shift(s))for s,t in [(0,20),(0,8),(8,12),(12,16),(16,20)]])
 need(abs(out[0][0]-out[1][0])<.3 and out[0][1]>3* out[0][-1]>0,'duration dependence')
 for size,m in d['modes'].items():
  need(m['D_min_all']>.5 and m['mean_N_max']<.05 and m['first']['R_ET_EL_int']<1 and m['first']['ampere_err_opt_int']>.3,'spectral control')
 for size,m in d['kicks'].items():
  for tag,row in m.items():
   v=row['velocities'];need((v['c_pos']['dv']<0)==('par' in tag) and (v['wa_pos']['dv']<0)==(size=='48' and 'par' in tag),'choice of centre')
   close(row['M_glob']['c_pos']*v['c_pos']['dv']/row['dP_mean'],1,.0003)
 return out
def pulse(d):
 data=d['pulse']
 need(len(data)==9 and all(r['overlap']==0 and r['D_min_all']>0 for r in data.values()),'nine runs')
 out=[]
 for amp in ['1','05']:
  for rad in ['r10','r12','r14']:
   rows=[]
   for idx,b in enumerate(data['BASE']['points']):
    if b['t']<19:continue
    core=b['w'][rad];pair=[]
    for sign in ['POS','NEG']:
     w,z=[data[k+'_'+sign+amp]['points'] for k in ['WAVE','BOTH']]
     need(w[idx]['t']==z[idx]['t']==b['t'],'time')
     u,q=w[idx]['w'][rad],z[idx]['w'][rad]
     def offset(m,n):return (q[m]-u[m])/(q[n]-u[n])-core[m]/core[n]
     pair.append([q['Px']-u['Px']-core['Px'],offset('Mx_W','W'),offset('Mx_core','S_core'),z[idx]['x']-b['x'],u['W']/w[0]['total']])
    rows.append(list(map(statistics.mean,zip(*pair))))
   p=statistics.mean(r[0]for r in rows)
   need(len(rows)==6 and rows[-1][1]>0>max(rows[-1][2:4]) and rows[-1][4]>.13,'centre or overlap')
   if rad=='r14':need(rows[1][3]>0>rows[2][3],'reversal')
   out.append([p]+rows[-1][1:])
 for i in range(3):need(3.8<out[i][0]/out[i+3][0]<3.91,'amplitude control')
 return out
def valid(z):return max(z['th_deg'],z['th_pk'])<45 and z['D_min']>.05 and abs(z['dW_rel'])<.005
def cutoff(d):
 data=d['cutoff'];o=[]
 def stops(k):return {name:next((z['t']for z in rows if not valid(z)),None)for name,rows in data[k].items()}
 p=stops('pulses')
 need(len(p)==9 and set(p)==set(d['pulse']),'matched runs')
 for name,t in p.items():
  need((t is None if name.startswith('WAVE') else t==6.72),'late cutoff')
  need([z['t']for z in data['pulses'][name]]==[z['t']for z in d['pulse'][name]['points']],'cross record')
 need(min(stops('64').values())==11.52 and max(stops('48').values())<=3.84,'first angle')
 for tag,axis in [('VX',0),('VZ',2),('OM',None)]:
  labels=[tag+'_'+s+('04' if axis!=None else '01')+'_64'for s in ('P','M')]
  pos,neg=[data['64'][s]for s in labels]
  pair=[(a,b) for a,b in zip(pos,neg,strict=True) if 4.8<=a['t']<=10.56]
  need(len(pair)==8 and all(a['t']==b['t'] and valid(a) and valid(b) for a,b in pair),'support')
  x=[a['t'] for a,b in pair]
  def odd(k):
   return [((a[k]-b[k]) if axis==None else a[k][axis]-b[k][axis])*.5 for a,b in pair]
  num=statistics.mean(odd('Jz_cm' if axis==None else 'P_tot'))
  out=[]
  for key in (['phi_rad','phi_vert'] if axis==None else ['c_pos','w14_pos','wa_pos']):
   y=odd(key);m=statistics.mean(x)
   slope=sum((t-m)*v for t,v in zip(x,y))/sum((t-m)**2 for t in x)
   out.append(num/slope)
  o.append(out)
 need(850<o[0][0]<880 and o[0][2]>4200 and o[1][0]*o[1][2]<0 and o[2][1]>o[2][0]>60000,'readings')
 return o
def trace(d):
 out=[]
 for c in d['trace'].values():
  need(c['min_projection2']>.30,'initial pole')
  for key in ['disk_start','disk_end','start','end']:
   w=c[key];close(w['winding'],1);need(w['margin']>0 and w['minLen']>0 and w['otherPole']<1,'boundary')
  for key in ['disk','box']:
   w=c['walls'][key]['18-54'];need(.95<w['measured']<=w['upper']<.99,'revised cap')
  r=c['rows'];need(len(r)==61,'sampling')
  for i,q in enumerate(r):
   close(q['t'],18+.6*i);close(q['W'],q['I']+.75*q['P']+q['ell']);close(q['E'],q['W']+.25*q['Q'])
  def avg(k):return sum(u[k]*(1 if j in (0,60) else 4 if j%2 else 2) for j,u in enumerate(r))/180
  def diff(k):return (r[-1][k]-r[0][k])/36
  rz=diff('Mz')+avg('wallZ')+avg('ell')+.75*avg('P')-avg('Kz')
  rr=diff('Mr')+avg('wallR')+2*avg('ell')-avg('Kr')
  need(r[0]['Q']<0<r[-1]['Q'] and diff('W')<0 and .9<avg('outW')<.92 and avg('I')>52,'leak')
  out.append([round(avg('I'),5),diff('W'),avg('outW'),abs(rr),abs(rz)])
 need(max(out[1][-2:])<min(out[0][-2:])<.17,'stress residual')
 return out

def main():
 d={n:load(n) for n in 's623 s624 s625 s626 s627 loop shape layer three modes kicks pulse cutoff trace'.split()}
 for fn in (theory,shape,layer,secants,pulse,cutoff,trace):print(fn.__name__,fn(d))
 for fn,path,val in [(theory,['s626','grids',-1,'surface',0,'dJ'],0),(layer,['layer','64shared','runs','+','inside'],'changed'),(layer,['layer','64shared','runs','+','outside'],'different'),(shape,['shape','A','peak'],64),(secants,['three','plus',0,'z_W'],100),(pulse,['pulse','WAVE_NEG1','overlap'],.1)]:
  w=copy.deepcopy(d);u=w
  for a in path[:-1]:u=u[a]
  u[path[-1]]=val
  try:fn(w)
  except ValueError:continue
  raise ValueError('mutation accepted')
 print('PASS feedback | coefficients, reduced histories and six rejected alterations')
if __name__=='__main__':main()
