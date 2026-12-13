"""Combine native images after validation, retaining case, frame and view identities."""
from __future__ import annotations

import csv
from pathlib import Path
from audit import ROOT,readj,sha,table
from frame_names import GROUPS,UNITS,catalogue

W=ROOT/'work'
R=ROOT/'results'
LABELS={n:caption for _,items in GROUPS for n,caption in items}
LABELS.update({
    'detail-low':'Horizontal cut at z = 5 mm, local scale',
    'detail-mid':'Horizontal cut at z = 57.5 mm, local scale',
    'plate-y0':'Metal and liquid at y = 0.01 mm',
    'cell-flank':'Temperature of the cell flanks',
    'body-broad':'Module exterior, 290 to 390 K',
    'cell-broad':'Mid-width vertical section, 290 to 390 K',
    'cell-peak':'Horizontal cut at z = 107 mm, local scale',
    'sheets':'Six aluminium spreaders',
    'fin-track':'Oblique section at y = −39 mm',
    'feet':'Heat flux into the plate from the sheet feet',
    'cell-direct':'Heat flux into the cells at their bases'
})
EXTRA=[
    ('detail','Reference details','Reference, fine SST','sst_fine'),
    ('lam','Laminar flow','Reference, fine laminar','laminar_fine'),
    ('layout_bank','Clustered · 1 mm','Clustered, coarse SST, 1 mm','fin_coarse_bank'),
    ('layout_near','Offset · 1 mm','Offset, coarse SST, 1 mm','fin_coarse_near'),
    ('layout_even','Alternating · coarse','Alternating, coarse SST, 1 mm','fin_coarse_even'),
    ('even','Alternating · 1 mm','Alternating, fine SST, 1 mm','fin_fine_even'),
    ('thick','Alternating · 4 mm','Alternating, fine SST, 4 mm','fin_fine_thick4'),
    ('eight','Eight sheets · 3 mm','Eight sheets, fine SST, 3 mm','fin_fine_eight'),
    ('tailored1','Peak · 6 mm total','Peak target, fine SST, 6 mm total','fin_fine_tailored1'),
    ('balanced1','Range · 6 mm total','Range target, fine SST, 6 mm total','fin_fine_balanced1'),
    ('joint1','Joint · 6 mm total','Joint target, fine SST, 6 mm total','fin_fine_joint1'),
    ('tailored4','Peak · 24 mm total','Peak target, fine SST, 24 mm total','fin_fine_tailored4'),
    ('balanced4','Range · 24 mm total','Range target, fine SST, 24 mm total','fin_fine_balanced4'),
    ('joint4','Joint · 24 mm total','Joint target, fine SST, 24 mm total','fin_fine_joint4')
]

def sources(rep):
    base=W/f'native_fine_{rep}'
    index=readj(base/'native_images.json')
    original=catalogue(index)
    table(R/'verification'/f'native_index_{rep}.csv',original)
    photos={}
    manifest=[]
    for item in original:
        key=item['key']
        manifest.append(dict(**item,series='fine',frame=key,study='sst_fine',configuration='Reference, fine SST',
                             saved=True,sha256=index[key]['sha256']))
        photos[key]=base/(key+'.png')
    for tag,category,label,stem in EXTRA:
        record=R/'paired'/stem/('native_'+tag+'_images.csv')
        if not record.exists():continue
        checked=list(csv.DictReader(record.read_text(encoding='utf-8-sig').splitlines()))
        assert checked and all(int(r['diff_pixels'])==0 for r in checked),tag
        directory=W/f'native_{tag}_{rep}'
        qc=readj(directory/'native_verification.json')
        assert not qc['camera_issues']+qc['section_issues']+qc['wall_issues']
        limits=directory/'contour_limits.csv'
        assert limits.is_file() and all(row['under_or_over']=='False' for row in csv.DictReader(limits.read_text().splitlines()))
        cfg=readj(directory/'config.json')
        assert cfg['source']==stem+'_'+rep==qc['source']
        data=readj(directory/'native_images.json')
        assert set(data)=={r['frame'] for r in checked if r['source']=='raw'}
        assert qc['frames']==len(data) and qc['all_escape']
        for frame in cfg['names']:
            meta=data[frame]
            group=tag.replace('_','-')
            key=group+'-'+frame
            assert key not in photos
            obj=meta['object']
            field=obj.get('field','mesh')
            legend=''
            if meta['legend']:
                scale=obj['range_options']
                legend=f"{scale['minimum']:g} to {scale['maximum']:g} {UNITS[field]}"
            manifest.append(dict(key=key,title=('Eight aluminium spreaders' if tag=='eight' and frame=='sheets' else LABELS[frame]),group=category,field=field,limits=legend,
                    name=obj['name'],view='view-'+frame,pixels=' × '.join(map(str,meta['actual_pixels'])),
                    series=tag,frame=frame,study=stem,configuration=label,saved=bool(cfg['save_views']),sha256=meta['sha256']))
            photos[key]=directory/(frame+'.png')
    assert len(photos)==len(manifest)
    for rec in manifest:
        assert sha(photos[rec['key']])==rec['sha256']
    table(R/'verification'/f'gallery_index_{rep}.csv',manifest)
    print('Checked',len(photos),'original images and captions',flush=True)
    return manifest,photos
