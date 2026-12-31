"""Portable mathematical subset. Standard library only, no network."""
from pathlib import Path
import tempfile,subprocess,sys,hashlib,json,re,shutil,runpy
root=Path(__file__).resolve().parent
def must(ok,label):
 if not ok:raise ValueError(label)
def verify_tree(root):
 listed={}
 for s in (root/'SHA256SUMS').read_text().splitlines():
  h,name=s.split('  ',1)
  must(name not in listed and re.fullmatch('[a-f0-9]{64}',h),name)
  listed[name]=h
 actual={}
 for p in root.rglob('*'):
  must(not p.is_symlink(),p)
  if p.is_file() and p!=root/'SHA256SUMS':
   actual[p.relative_to(root).as_posix()]=hashlib.sha256(p.read_bytes()).hexdigest()
 must(actual==listed,'file inventory or digest mismatch '+str(set(actual.items())^set(listed.items()))[:150])
def audit_books(p):
 sec=p['sections']
 contents=json.loads((root/'books/contents.json').read_text())
 must(set(contents)=={x['file'] for x in sec.values()},'book files')
 allrefs=set()
 for name,c in contents.items():
  expected=[k for k in sec if sec[k]['file']==name]
  must(c['main']==expected,name)
  order=c['order']
  must(len(set(order))==len(order) and set(order)==set(c['prior']+expected),name)
  must([k for k in order if k in expected]==expected,name)
  must([k for k in order if k not in expected]==c['prior'],name)
  required=set()
  def include(k):
   if k in required:return
   required.add(k)
   for prev in sec[k]['prior']:include(prev)
  for k in expected:include(k)
  must(set(order)==required,name)
  text=(root/'books'/name).read_text()
  pos=-1
  for k in order:
   idx=text.index('<a id="s'+k+'"></a>')
   must(idx>pos and all(u in order[:order.index(k)] for u in sec[k]['prior']),(name,k))
   pos=idx
   must(sec[k]['boundary'] in text,(name,k,'limit'))
  anchors=re.findall(r'<a id="([^"]+)"',text)
  must(len(anchors)==len(set(anchors)) and set(re.findall(r'\]\(#([\w.-]+)\)',text))<=set(anchors),name)
  must(set(c['extracts'])=={str(n) for k in expected for n in sec[k]['readings']},name)
  for n,h in c['extracts'].items():
   path,tag=p['studies'][n].split('#')
   mark='<a id="'+tag+'"></a>'
   source=(root/path).read_text().split(mark)[1].split('<a id="p')[0].strip().split('\n## ')[0].strip()
   actual=text.split(mark)[1].split('<a id="p')[0].strip().split('\n',1)[1].strip()
   must(source==actual and hashlib.sha256(actual.encode()).hexdigest()==h,(name,n))
   allrefs.add(n)
 print('PASS | 11 extended readings,',len(allrefs),'distinct extracts verified against local sources')
def audit_routes(p):
 nodes=p['sections']
 def visit(k,path):
  must(k not in path,('dependency cycle',k))
  node=nodes[k]
  must(bool(node['regime']) and all(t in p['regimes'] for t in node['regime']),k)
  must(node['boundary'] and node['kind'],k)
  doc=(root/node['file']).read_text().split('id="s'+k+'"')[1].split('<a id=')[0]
  must(node['boundary'] in doc and len(doc.split())>=80,k)
  for previous in node['prior']:
   must(nodes[previous]['kind']!='open',previous)
   must('#s'+previous+')' in doc,(previous,k))
   visit(previous,path+(k,))
 for key in nodes:visit(key,())
 must(set('DF')<=set(nodes['10.6']['requires']),'majority')
 must('5.3' in nodes['5.4']['prior'] and 'edge' in nodes['5.4']['regime'],'shape')
 must('7.1' in nodes['6.1']['prior'],'fibre')
 must('comparison' in nodes['8.2']['regime'] and 'dilation' in nodes['8.2']['regime'],'infimum')
 must('envelope' in nodes['9.2']['regime'],'envelope')
 # Negative tests exercise the structural checks independently of a file digest.
def audit_shape():
 mod=runpy.run_path(str(root/'replay.py'))
 for rho in [0,1,2.1]:
  try:mod['invert'](1.5,3.,rho*3)
  except ValueError:pass
  else:raise ValueError('inadmissible angular ratio')
 cases=mod['run']()
 must([row['ratio'] for row in cases]==[2.,1.75,1.5],'shape cases')
 for row in cases:
  target=[1.5,3.,3*row['ratio']]
  errs=[max(abs(a-b) for a,b in zip(val,target,strict=True)) for val in row['readings']]
  must(len(errs)==3 and errs[-1]<1.e-8 and errs[-1]<errs[0],errs)
 must(abs(cases[0]['scale']-6/mod['pi']**2)<1.e-12 and cases[0]['b']==0,'coincidence')
 print('PASS | 3 shape inversions, 3 refinements, 3 invalid ratios rejected')
 bad=mod['invert'](1.5,3.,3.03)
 must(abs(bad['forward']-1.01)<1.e-12 and 0<bad['one_minus_m']<1e-40 and bad['m'] is None,'near endpoint')
 try:mod['invert'](1.5,3.,3.003)
 except ValueError:pass
 else:raise ValueError('unresolved endpoint')
 print('PASS | 1.01 inverse checked by logarithmic quadrature, 1.001 refused')

def verify():
 verify_tree(root)
 p=json.loads((root/'paths.json').read_text())
 allowed=set('ABCDEFGJ')|{'N1','N2','N3'}
 must(set(p['dependencies'])==allowed,'derivation keys')
 def walk(k,seen):
  must(k not in seen,k)
  if k not in allowed:
   must(k in {'square','radial','envelope'},k)
   return
  for sub in p['dependencies'][k]:walk(sub,seen|{k})
 for k in allowed:walk(k,set())
 audit_routes(p)
 import copy
 for change in ['cycle','edge','envelope']:
  alt=copy.deepcopy(p)
  if change=='cycle':alt['sections']['0.1']['prior']=['0.1']
  if change=='edge':alt['sections']['5.4']['regime'].remove('edge')
  if change=='envelope':alt['sections']['9.2']['regime'].remove('envelope')
  try:audit_routes(alt)
  except ValueError:pass
  else:raise ValueError('bad route accepted')
 audit_shape()
 runpy.run_path(str(root/'survival/profile.py'))['main']()
 runpy.run_path(str(root/'survival/flight/check.py'))['main']()
 runpy.run_path(str(root/'survival/windows.py'))['main']()
 runpy.run_path(str(root/'survival/observe.py'))['main']()
 for name in ('turn','observer','cell'):runpy.run_path(str(root/'circulation'/(name+'.py')))['main']()
 runpy.run_path(str(root/'limits/check.py'))['main']()
 runpy.run_path(str(root/'feedback/read.py'))['main']()
 runpy.run_path(str(root/'return_check.py'))['main']()
 must(sum(len(x['prior']) for x in p['sections'].values())==243,'dependencies')
 must(len({n for x in p['sections'].values() for n in x['readings']})==256,'readings')
 runpy.run_path(str(root/'field_check.py'))['main']()
 idx=json.loads((root/'rebuild/inputs.json').read_text())
 must(set(idx)==set(map(str,range(604,623))),'program set')
 for n,rec in idx.items():
  for ext,label in [('py','portable_program'),('json','record')]:
   must(hashlib.sha256((root/('rebuild/s'+n+'.'+ext)).read_bytes()).hexdigest()==rec[label],(n,label))
  if int(n) in (610,611):
   key={'610':'radial','611':'ordered'}[n]
   subset=json.loads((root/'field_samples.json').read_text())[key]
   raw=json.loads((root/('rebuild/s'+n+'.json')).read_text())
   must(subset.pop('source_sha256')==rec['record'] and all(val==raw[k] for k,val in subset.items()),n)
  if int(n) in (604,605):
   key={'604':'flux','605':'static'}[n]
   old=json.loads((root/'returns.json').read_text())[key]
   must(old['source']==rec['record'] and old['rows']==json.loads((root/('rebuild/s'+n+'.json')).read_text())[key],n)
 print('PASS | 19 portable inputs and records. NumPy and SciPy rerun is a separate command.')
 runpy.run_path(str(root/'axis_check.py'))['main']()
 runpy.run_path(str(root/'transport.py'))['main']()
 audit_books(p)
 order=re.findall(r'\[([0-9]+[.][0-9]+)\]\(', (root/'DEPENDENCIES.md').read_text().splitlines()[6])
 must(len(order)==len(p['sections']) and set(order)==set(p['sections']),'global reading order')
 for key in order:
  must(set(p['sections'][key]['prior'])<=set(order[:order.index(key)]),key)
 extra=runpy.run_path(str(root/'outcomes.py'))
 extra['main']()
 extra['self_test'](json.loads((root/'intervals.json').read_text()))
 survey=runpy.run_path(str(root/'survey.py'))['verify']
 original=json.loads((root/'observations.json').read_text())
 survey(original)
 for which in ('wrap','momentum','cap','gate'):
  test=copy.deepcopy(original)
  if which=='wrap':test['coarse']['series'][-1]['oriented'][0]['wrap'][0]=1
  if which=='momentum':test['control']['releases']['S340A_COMP_A60']['values']['P_tot'][0]*=.8
  if which=='cap':test['series']['33']['B1_KEEP_LATERAL_BREACH_HIT']['keep_N3_max_4p5'][-1]=1.
  if which=='gate':test['control']['probe_count']=1
  import contextlib,io
  try:
   with contextlib.redirect_stdout(io.StringIO()):survey(test)
  except ValueError:pass
  else:raise ValueError('mutation accepted '+which)
 print('PASS | rejected altered wrapping, momentum, boundary and probe count')
 must(len(p['sections'])==190 and len(set(a['file'] for a in p['sections'].values()))==11,'chapters')
 must(set(p['studies'])==set(map(str,range(143,725))),'studies')
 for i,s in p['sections'].items():
  doc=(root/s['file']).read_text()
  must(doc.count('id="s'+i+'"')==1 and s['title'] in doc,i)
  must(all(k in allowed for k in s['requires']),i)
  for n in s['readings']:must(p['studies'][str(n)] in doc,n)
 for k,url in p['studies'].items():
  name,_,a=url.partition('#')
  must((root/name).is_file() and (not a or 'id="'+a+'"' in (root/name).read_text()),k)
 for f in root.rglob('*.md'):
  s=f.read_text()
  must(not re.search(r'(?i)https?://|[а-яё]',s),f.name)
  for addr in re.findall(r'\]\(([^) \n]+\.(?:py|md|json)(?:#[\w.-]+)?)\)',s):
   loc=(f.parent/addr.partition('#')[0]).resolve()
   must(loc.is_relative_to(root) and loc.is_file(),addr)
 with tempfile.TemporaryDirectory() as tmp:
  clean=Path(tmp)
  shutil.copyfile(root/'base/derive.py',clean/'derive.py')
  result=subprocess.check_output([sys.executable,'-IBS','derive.py'],cwd=clean,text=True,timeout=60)
  gen=json.loads(result)
  test=runpy.run_path(str(root/'base/test.py'))
  test['verify'](gen)
  saved=json.loads((root/'base/values.json').read_text())
  test['verify'](saved)
  def compare(x,y):
   if isinstance(x,dict):
    must(set(x)==set(y),'keys')
    for k in x:compare(x[k],y[k])
   elif isinstance(x,list):
    must(len(x)==len(y),'length')
    for a,b in zip(x,y):compare(a,b)
   elif type(x)==float:must(abs(x-y)<=1e-8*(1+abs(y)),(x,y))
   else:must(x==y,(x,y))
  compare(gen,saved)
 for f in ['base/profile_check.py','base/test_algebra.py','base/test.py','exchange.py']:
  subprocess.run([sys.executable,'-IBS','-O',f],check=True,cwd=root,timeout=60)
 print('PASS | 11 volumes, 190 routes, 79 grouped studies, 183 continuations | integrity and selected calculations only')
def check_markup(base):
 def inspect(text):
  fence=False;size=0;rows=0
  for no,line in enumerate(text.splitlines(),1):
   t=line.strip()
   if t.startswith("```"):
    fence=not fence;size=0;continue
   if fence:continue
   if '$$' in t or r'\operatorname' in t or r'\(' in t or t.startswith(r'\['):raise ValueError(('delimiter',no))
   if t.startswith('|') and t.endswith('|'):
    for m in re.finditer(r'\$`([^`]+)`\$',t):
     if re.search(r'(?<!\\)\|',m[1]):raise ValueError(('pipe',no))
    width=len(re.split(r'(?<!\\)\|',t))-2
    if size and size!=width:raise ValueError(('columns',no))
    rows+=1;size=width
   else:size=0
   if '$' in re.sub(r'\$`[^`]+`\$|`[^`]*`','',t):raise ValueError(('inline',no))
  if fence:raise ValueError('fence')
  return rows
 n=0
 for f in base.rglob('*.md'):
  try:n+=inspect(f.read_text())
  except ValueError as ex:raise ValueError(f.name,ex)
 inspect('| symbol | $`x`$ and $`y`$ |\n|---|---|\n| $`x`$ | $`y`$ |')
 for bad in ['| $`|x|`$ |','| x | y |\n| z |','$`x`', '```math\nx']:
  try:inspect(bad)
  except ValueError:continue
  raise ValueError('bad markup accepted')
 print('PASS source markup',n,'table lines and four rejected mutations')

if __name__=='__main__':
 subprocess.run([sys.executable,'-IBS','-O',str(root/'transfer/check.py')],check=True)
 subprocess.run([sys.executable,'-IBS','-O',str(root/'variation/check.py')],check=True)
 verify()
 check_markup(Path(__file__).parent)
