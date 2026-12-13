"""Assemble shareable offline and static editions from two independently packaged results."""
from pathlib import Path
import base64, hashlib, gzip, json, re, sys, csv
ROOT=Path(__file__).resolve().parents[1]
V=ROOT/'viewer'
OUT=ROOT/'review'
VER=ROOT/'results/verification'

def sha(data):
    return hashlib.sha256(data).hexdigest()
def sha_file(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
    return p.read_text(encoding='utf8')
def store(out,data):
    out.parent.mkdir(exist_ok=True,parents=True)
    if isinstance(data,str):data=data.encode('utf8')
    if not out.is_file() or sha_file(out)!=sha(data):
        out.write_bytes(data)
    assert sha_file(out)==sha(data)
def write(p,d):
    store(p,json.dumps(d,ensure_ascii=False,indent=2))
def unpack(file):
    pattern=r'<script type="application/octet-stream" id="arr_([\w\-]+)">([^<]+)</script>'
    with file.open(encoding='utf8') as inp:
        info=json.loads(next(inp).split('>',1)[1].split('</script>')[0])
        names=set()
        yield 'dataset',info
        for line in inp:
            m=re.fullmatch(pattern,line.strip())
            assert m and m[1] not in names,line[:82]
            names.add(m[1])
            yield m[1],base64.b64decode(m[2],validate=True)

def verify():
    a,b=[ROOT/'work/atlas'/('archive_'+c+'.txt') for c in 'ab']
    assert sha_file(a)==sha_file(b)
    return a
def materials():
    raw=read(V/'atlas.html')
    css=read(V/'atlas.css')
    js=read(V/'internal.js')+'\n'+read(V/'atlas.js')
    for word in ['Segoe UI','Arial','Georgia','sans-serif','monospace']:
        assert word not in css and word not in js
    assert 'Times New Roman' in css and 'Times New Roman' in js
    for key in ['guide','sampling']:
        raw=raw.replace('<!--'+key.upper()+'-->',read(V/(key+'.html')))
        css+='\n'+read(V/(key+'.css'))
        prefix=read(V/'patch_model.js')+'\n' if key=='sampling' else ''
        js=js.replace('try{start()}',prefix+read(V/(key+'.js'))+'\ntry{start()}')
    raw=raw.replace('<!--ASSEMBLY-->',read(V/'assembly.html'))
    css+='\n'+read(V/'assembly.css')
    source='const assemblyGeometry='+read(V/'geometry.json').strip()+';\n'
    source+='\n'.join(read(V/f) for f in ['assembly_mesh.js','assembly_draw.js','assembly.js'])
    js=js.replace('try{start()}',source+'\ntry{start()}')
    if (V/'plate.html').is_file():
        raw=raw.replace('<!--PLATE-->',read(V/'plate.html'))
        css+='\n'+read(V/'plate.css')
        js=js.replace("try{start()}",read(V/'plate_mesh.js')+'\n'+read(V/'plate.js')+"\ntry{start()}")
    if (V/'outlets.html').is_file():
        raw=raw.replace('<!--OUTLETS-->',read(V/'outlets.html'))
        css+='\n'+read(V/'outlets.css')
        js=js.replace("try{start()}",read(V/'outlets.js')+"\ntry{start()}")
    if (V/'operating.html').is_file():
        raw=raw.replace('<!--OPERATING-->',read(V/'operating.html'))
        css+='\n'+read(V/'operating.css')
        js=js.replace("try{start()}",read(V/'operating.js')+"\ntry{start()}")
    if (V/'reverse.html').is_file():
        raw=raw.replace('<!--REVERSE-->',read(V/'reverse.html'))
        css+='\n'+read(V/'reverse.css')
        js=js.replace("try{start()}",read(V/'reverse.js')+"\ntry{start()}")
    if (V/'study.html').is_file():
        raw=raw.replace('<!--STUDY-->',read(V/'study.html')).replace('<!--STUDYLINK-->',
              '<button data-page="design" aria-pressed="false">Design</button>')
        css+='\n'+read(V/'study.css')
        campaign=read(V/'study.js')
        campaign=campaign.replace('/*LAYOUTS*/',read(V/'layouts.json').strip())
        campaign=campaign.replace('/*CASES*/',read(V/'variants.json').strip())
        js=js.replace("try{start()}",read(V/'conduction.js')+"\n"+campaign+"\ntry{start()}")
    if (V/'gauges.html').exists():
        raw=raw.replace('<!--GAUGES-->',read(V/'gauges.html')).replace('<!--GAUGELINK-->',
              '<a id="toGauges" class="link" href="#/gauges" hidden>Sheet thickness ↗</a>')
        css+='\n'+read(V/'gauges.css')
        js=js.replace('try{start()}',read(V/'gauge_model.js')+'\n'+read(V/'gauges.js')+'\ntry{start()}')
    if (V/'contact.html').exists():
        raw=raw.replace('<!--BASE-->',read(V/'contact.html'))
        css+='\n'+read(V/'contact.css')
        data=read(V/'base.json').strip()
        code=read(V/'contact.js').replace('/*THERMALDATA*/',data)
        js=js.replace('try{start()}',read(V/'base_solver.js')+'\n'+code+'\ntry{start()}')
        cert=VER/'base_solver.json'
        if not cert.exists():cert=ROOT/'data/sensitivity/base_solver.json'
        tested=json.loads(read(cert))
        assert tested['data']==sha_file(V/'base.json') and tested['js']==sha_file(V/'base_solver.js')
        assert tested['max_error_K']<1.e-8
    assert raw.count('<!--ARCHIVE-->')==raw.count('<!--SCRIPT-->')==raw.count('<!--STYLE-->')==raw.count('<!--COVER-->')==1
    template=raw.replace('<!--STYLE-->','<style>\n'+css+'\n</style>').replace('<!--SCRIPT-->','<script>\n'+js+'\n</script>')
    illustration=V/'cover.png'
    if not illustration.is_file():illustration=ROOT/'docs/cover.png'
    return template,illustration.read_bytes()
def offline():
    a=verify()
    template,cover=materials()
    out=OUT/'Atlas.html'
    html=template.replace('<!--COVER-->','data:image/png;base64,'+base64.b64encode(cover).decode())
    first,last=html.split('<!--ARCHIVE-->')
    out.parent.mkdir(exist_ok=True,parents=True)
    with out.open('wb') as handle:
        handle.write(first.encode('utf8'))
        with a.open('rb') as arc:
            while block:=arc.read(1048576):handle.write(block)
        handle.write(last.encode('utf8'))
    write(VER/'atlas.json',dict(package_sha256=sha_file(a),package_b_sha256=sha_file(a.with_name('archive_b.txt')),
          html_bytes=out.stat().st_size,html_sha256=sha_file(out),cover=sha(cover)))
    print('Offline atlas',round(out.stat().st_size/1e6,2),'MB',sha_file(out),flush=True)

def site():
    a=verify()
    p=OUT/'site'
    template,cover=materials()
    store(p/'cover.png',cover)
    store(p/'.nojekyll',b'')
    expected={x['quantity']:x['sha256'] for x in csv.DictReader(read(VER/'atlas_a.csv').splitlines())}
    gallery=VER/'gallery_index_a.csv'
    assert sha_file(gallery)==sha_file(VER/'gallery_index_b.csv')
    native=list(csv.DictReader(read(gallery).splitlines()))
    assert len(native)>=50
    expected.update({'pic_'+item['key']:item['sha256'] for item in native})
    info=None;ext={}
    for name,data in unpack(a):
        if name=='dataset':
            info=data
            continue
        h=sha(data)
        assert h==expected[name],name
        if name.startswith('pic_'):
            payload=data;url='fluent/'+name[4:]+'.png'
        else:
            payload=gzip.compress(data,compresslevel=6,mtime=0)
            assert gzip.decompress(payload)==data
            url='fields/'+name+'.pack'
        store(p/url,payload)
        ext[name]=dict(hash_file=sha(payload),sha256=h,bytes=len(data),gzip=not name.startswith('pic_'),url=url)
    assert set(ext)==set(expected)
    info['external']=ext
    doc=template.replace("img-src data: blob:;", "img-src 'self' data: blob:; connect-src 'self' blob:;")
    doc=doc.replace('<!--COVER-->','cover.png')
    doc=doc.replace('<!--ARCHIVE-->','<script type="application/json" id="dataset">'+json.dumps(info,ensure_ascii=False,separators=(',',':'))+'</script>')
    store(p/'index.html',doc)
    listing={s.relative_to(p).as_posix():dict(bytes=s.stat().st_size,sha256=sha_file(s)) for s in p.rglob('*') if s.is_file()}
    assert set(listing)=={x['url'] for x in ext.values()}|{'index.html','cover.png','.nojekyll'}
    write(VER/'site.json',listing)
    print('Static edition',len(listing),round(sum(r['bytes'] for r in listing.values())/1e6,3),'MB',flush=True)

if __name__=='__main__':
    for opt in sys.argv[1:] or ['offline','site']:
        {'offline':offline,'site':site}[opt]()
