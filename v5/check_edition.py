"""Cross-check the current reviews, mathematical readings and evidence snapshot."""
from pathlib import Path
import hashlib,json,re
here=Path(__file__).resolve().parent
def need(test,why):
    if not test:raise ValueError(why)
def check(root=here):
    def read(rel):return (root/rel).read_text()
    def data(rel):return json.loads(read(rel))
    d=data('edition.json')
    tag=d['version'];last=d['through'];s=read('STATUS.md')
    need(tag in s and 'through study '+str(last) in s,'edition date')
    embedded=(root.parent/'verify_all.py').is_file() and (root.parent/'v5')==root
    entries=[f for f in d['entrances'] if embedded or f.startswith('v5/')]
    for f in entries:
        text=(root.parent/f).read_text() if not f.startswith('v5/') else read(f[3:])
        need(tag in text and 'STATUS.md' in text,('outdated entry',f))
    for f in d['views']:
        text=read(f)
        need('STATUS.md' in text and 'blob/v5.1.0/' not in text,('old source link',f))
    need((not embedded or tag in (root.parent/'CITATION.cff').read_text()) and tag in read('RELEASE_NOTES.md'),'metadata')
    cards=data('lineage/passports.json')
    codes={q['code']for q in cards}
    need(len(d['topics'])==len(d['texts'])==10,'ten reviews')
    vv=data('versions.json')
    for i,(r,z) in enumerate(zip(d['topics'],vv,strict=True)):
        file=r['review']
        need(r['id']==z['id']==f'{i:02}' and z['path']==file and file in s and r['passport'] in codes,'route')
        txt=read(file)
        review,old=txt.split('## Historical text',1)
        need(hashlib.sha256(old.encode()).hexdigest()==d['texts'][Path(file).name],('historical change',file))
        intro=review.split('### Review at 5.0.0')[0]
        need(file+'#current)' in read('HISTORY.md') and '[Current review](#current)' in intro
             and txt.count('id="current"')==1 and intro.index('id="current"')<intro.index('**Current result')
             and 'id="review"' in review[len(intro):],('review anchors',file))
        for k in (tag,'through '+str(last),r['volume'],r['problem'],'#'+r['passport'],'How to check it','**Open.**',z['doi'],z['concept']):
            need(k in intro,(file,k))
    for name in data('BLIND/books/contents.json'):
        a,b=[read(path+name).split('\n',2)[-1].split('\n\n',1)for path in ('BLIND/','BLIND/books/')]
        need(a[0]==b[0] and a[0].startswith('### Reading through '+str(last)),('reading',name))
        need(a[1].split('\n\n')[:2]==b[1].split('\n\n')[:2],('scope mismatch',name))
    prog=data('programme.json')['domains']
    need(len(d['domains'])==16 and all(k['result'].endswith(t) for k,t in zip(prog,d['domains'],strict=True)),'open questions')
    need([r['id'] for r in prog]==[f'P{i:02}'for i in range(1,17)],'domains')
    for k in d['extensions']:
        need(k in read('ASK.md') and (root/'BLIND_START'/(k+'.md')).is_file(),k)
    ids=[int(k)for k in data('encounters/studies/index.json')]
    need(sorted(ids)==list(range(725,last+1)),'study coverage')
    listing=read('encounters/INDEX.md')
    for i in ids:
        need(all(f'studies/s{i}.{x}' in listing and (root/f'encounters/studies/s{i}.{x}').is_file()for x in ('py','json')),('study links',i))
    need(str(last+1) in read('encounters/replay.py') and str(len(ids))+' studies' in read('encounters/REPLAY.md'),'replay')
    db=data("encounters/studies/index.json")
    for i in ids:
        r=db[str(i)]
        for name,digest in {**r["portable"],f"s{i}.json":r["reference"]}.items():
            need(hashlib.sha256((root/"encounters/studies"/name).read_bytes()).hexdigest()==digest,("replay",i,name))
    print('PASS',tag,'10 reviews and preserved texts, 11 paired volumes, 16 open problems,',len(ids),'examples,',len(entries),'entries and',len(d['views']),'views')
if __name__=='__main__':check()
