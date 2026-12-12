"""Repeat derived figures from the matching independent solve and compare pixel data."""
import sys, subprocess,json,os
from pathlib import Path
from audit import ROOT,sha,write,table
from PIL import Image,ImageChops
import numpy as np

def run(stem='sst_fine'):
    out=ROOT/'review'/'repeat'/stem
    out.mkdir(parents=True,exist_ok=True)
    primary=ROOT/'report'/'figures'
    def call(prog,*args):
        subprocess.run([sys.executable,str(ROOT/'src'/(prog+'.py')),*map(str,args)],check=True,cwd=ROOT)
    if stem=='sst_fine':
        call('plates','bends',stem+'_b',out)
        call('maps',stem+'_b',out)
        call('balance_plot',stem+'_b',out)
        call('volumes',stem+'_b',out,1.2)
    else:
        call('volumes',stem+'_b',out,1.2,'stack,pairs')
    rows=[]
    for p in sorted(out.rglob('*.png')):
        q=primary/p.relative_to(out)
        a=Image.open(p).convert('RGB');b=Image.open(q).convert('RGB')
        assert a.size==b.size
        dif=np.asarray(ImageChops.difference(a,b))
        exceed=np.any(dif!=0,axis=2)
        rows.append(dict(figure=str(p.relative_to(out)),width=a.width,height=a.height,
                         max_abs=int(np.max(dif)),different_pixels=int(exceed.sum()),first=sha(q),second=sha(p)))
        print(rows[-1]['figure'],int(np.max(dif)),int(exceed.sum()),flush=True)
    table(ROOT/'results'/'paired'/stem/'derived_images.csv',rows)
    assert rows and all(r['different_pixels']==0 for r in rows)
    if stem=='sst_fine':
        a=np.load(ROOT/'results'/(stem+'_a')/'sections.npz')
        b=np.load(out/'sections.npz')
        dif={k:float(np.abs(a[k]-b[k]).max()) for k in a}
        write(ROOT/'results'/'paired'/stem/'sections.json',dif)
        assert max(dif.values())<1e-7
if __name__=='__main__':run(*sys.argv[1:])

