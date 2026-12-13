"""Start a local, double-precision Ansys Fluent 2025 R2 calculation or postprocessor."""
import argparse,json,os,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT/'src'
def directed_mesh(source, target, reverse):
    """Switch only port boundary types in an ASCII Fluent mesh, before reading it."""
    import re
    assert reverse and set(reverse) <= set('abc') and len(set(reverse)) == len(reverse)
    original=source.read_bytes()
    def switch(data):
        zones=re.findall(rb'(?m)^\(45 \((\d+) (velocity-inlet|pressure-outlet) ((?:inlet|outlet)-[abc])\)\(\)\)$',data)
        assert len(zones)==6 and len(set(z[2] for z in zones))==6
        kinds={b'velocity-inlet':b'a',b'pressure-outlet':b'5'}
        for zid,kind,name in zones:
            if name.decode()[-1] not in reverse:
                continue
            other=next(key for key in kinds if key!=kind)
            header=rb'(?m)^(\(13 \('+('%x'%int(zid)).encode()+rb' [0-9a-f]+ [0-9a-f]+ )'+kinds[kind]+rb'( [034]\)\()$'
            data,count=re.subn(header,lambda m:m[1]+kinds[other]+m[2],data)
            assert count==1
            label=b'(45 ('+zid+b' '+kind+b' '+name+b')())'
            assert data.count(label)==1
            data=data.replace(label,label.replace(kind,other))
        return data
    updated=switch(original)
    assert updated!=original and switch(updated)==original
    assert source.resolve()!=target.resolve()
    target.write_bytes(updated)
    return target

def launch(job,mesh='pilot',worker='probe',threads=4,graphics=False,extra=None,read=None):
    path=ROOT/'work'/job
    assert path.resolve().is_relative_to((ROOT/'work').resolve())
    path.mkdir(exist_ok=True,parents=True)
    env=os.environ.copy()
    env.pop('PYTHONPATH',None)
    env.pop('PYTHONHOME',None)
    tmp=ROOT/'work'/'tmp'
    tmp.mkdir(exist_ok=True)
    for key in ['TEMP','TMP','TMPDIR','FLUENT_TMPDIR','AWP_TEMP_DIR','ANSYS_TEMP_DIR']:
        env[key]=str(tmp)
    env.update(CW2_ROOT=str(ROOT),PYTHONDONTWRITEBYTECODE='1',FLUENT_NO_WEB_BROWSER='1',AWP_LOCALE252='en-us')
    exe=Path(env['AWP_ROOT252'])/'fluent/ntbin/win64/fluent.exe'
    cfg=dict(mesh=mesh,worker=worker,**(extra or {}))
    (path/'config.json').write_text(json.dumps(cfg,indent=2))
    journal=path/'run.jou'
    read=read or ROOT/'work/mesh'/(mesh+'.msh')
    read=Path(read).resolve()
    assert read.is_file()
    if cfg.get('reverse') and worker=='solve' and read.suffix=='.msh':
        read=directed_mesh(read,path/'directed.msh',cfg['reverse'])
    check='/mesh/check\n/mesh/quality\n' if read.suffix=='.msh' else ''
    extra_read=''
    if cfg.get('read_data'):
        data=Path(cfg['read_data']).resolve()
        assert data.is_file()
        extra_read='/file/read-data "'+data.as_posix()+'"\n'
    pair=''
    if worker=='solve' and read.suffix=='.msh':
        pair=f"""(%py-exec "exec(open('{(SRC/'pair.py').as_posix()}', encoding='utf-8').read())")\n"""
    after=''
    if worker=='native':
        after=f"""(%py-exec "exec(open('{(SRC/'scene_check.py').as_posix()}', encoding='utf-8').read())")\n"""
    journal.write_text('/file/confirm-overwrite no\n'+
            f'/file/read-case "{read.as_posix()}"\n'+extra_read+check+pair+
            f'''(%py-exec "exec(open('{(SRC/'inside.py').as_posix()}', encoding='utf-8').read())")\n'''+after+'/exit ok\n', encoding='utf-8')
    args=[str(exe),'3ddp','-t'+str(threads),'-wait','-i',str(journal)]
    if not graphics:
        args.insert(3,'-g')
    else:
        driver=cfg.get('driver','opengl2-mesa')
        assert driver in {'opengl2-mesa','opengl2','dx11','msw'}
        args[3:3]=['-hidden','-driver',driver]
    start=time.time()
    print(job,worker,mesh,'running',flush=True)
    with (path/'process.log').open('w') as log:
        window=subprocess.STARTUPINFO()
        window.dwFlags|=subprocess.STARTF_USESHOWWINDOW
        window.wShowWindow=subprocess.SW_HIDE
        proc=subprocess.Popen(args,cwd=path,env=env,stdout=log,stderr=subprocess.STDOUT,
                              creationflags=subprocess.CREATE_NO_WINDOW,startupinfo=window)
        code=proc.wait()
    end=path/'done.json'
    good=end.exists() and end.stat().st_mtime>=start-1 and json.loads(end.read_text())['ok']
    print('exit',code,'job status',good,'time',time.time()-start,flush=True)
    if not good:
        f=path/'issue.log'
        if f.is_file(): print(f.read_text(encoding='utf-8',errors='replace')[-3000:])
        raise RuntimeError('Check Fluent transcript in '+str(path))
    return path

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("job")
    p.add_argument("--mesh",default='pilot')
    p.add_argument("--worker",default='probe')
    p.add_argument("--graphics",action="store_true")
    p.add_argument("--read")
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--config",type=Path)
    args=p.parse_args()
    extra=json.loads(args.config.read_text(encoding="utf-8-sig")) if args.config else {}
    launch(args.job,args.mesh,args.worker,args.threads,args.graphics,extra,args.read)
