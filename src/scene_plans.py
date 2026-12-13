"""Release visuals in consecutive, bounded Fluent sessions, one process at a time."""
from experiments import write
from audit import ROOT,readj
from pathlib import Path
import json,sys
W=ROOT/'work'
ROOT_NAMES=('assembly coolant-speed wall-t temperature-mid cell-vertical plate-through cell-hot pressure '
            'wall-q wall-shear wall-y bend-mesh throat-mesh pipe-close stack-mesh combined-mesh speed-path heat-path '
            'speed-return speed-near pressure-return pressure-surface speed-upper temperature-upper temperature-lower '
            'temperature-return temperature-near plate-cover plate-lower plate-t inside-plate plate-inlet plate-return '
            'plate-bore bottom-t bottom-q exit-t exit-speed cell-x29 cell-x185 cell-x337 cell-y39 cell-ym39 cell-y68 '
            'layer-5 layer-57p5 layer-92 cell-surface cuts-stack cuts-plate')
FINS=('assembly cell-vertical body-broad cell-broad sheets fin-track plate-through plate-cover wall-q wall-t '
      'temperature-mid cell-surface cell-peak cell-direct feet cuts-stack')
def render(stem,tag,mesh,names,params=None,overrides=None,save=False,size=2352):
    defaults=readj(W/'autolegend.json')
    batch=[]
    for rep in 'ab':
        run=stem+'_'+rep
        source=W/run
        job='native_'+tag+'_'+rep
        path=W/job
        cfg=dict(params or {})
        cfg.update(defaults)
        cfg.update(overrides or {})
        case=source/'Channel3.cas.h5'
        cfg.update(source=run,plots=['paper'],names=names.split(),driver='opengl2',save_views=save,
                   pixel_width=size,read_data=str(source/'Channel3.dat.h5'),case_file=str(case))
        batch.append(dict(job=job,mesh=mesh,worker='native',extra=cfg,read=str(case),graphics=True))
        if save:
            extra=dict(params or {})
            extra.update(source=run,plots=['reload'],names=[],driver='opengl2',save_views=False,
                       read_data=str(path/'Channel3.dat.h5'),case_file=str(path/'Channel3.cas.h5'))
            batch.append(dict(job='reload_'+tag+'_'+rep,mesh=mesh,worker='native',extra=extra,graphics=True,read=extra['case_file']))
    return batch
def plans():
    ref=render('sst_fine','fine','fine',ROOT_NAMES,save=True)
    write('reference_images',ref)
    refine=render('sst_fine','detail','fine','detail-low detail-mid cell-flank plate-y0')
    lam=render('laminar_fine','lam','fine','speed-return speed-near temperature-return temperature-near exit-speed exit-t',
               dict(model='laminar'))
    paper=dict(Tplate=[294.,300.],Tfluid=[293.15,300.],heat_flux=[-500.,23000.])
    fins=dict(positions=[1,3,5,7,9,11],insert_width_mm=1.)
    sheet=render('fin_fine_even','even','fine_even',FINS,fins,
                 dict(Tplate=[294.5,298.5],Tfluid=[293.15,298.15],heat_flux=[-500.,17500.],
                  Tcell=[290.,330.],Tsurface=[323.,325.],Tpkviz=[323.,325.],
                  direct_flux=[-950.,-550.],foot_flux=[90000.,120000.]),True)
    study=[]
    for name,places in [('bank',[1,2,3,4,5,6]),('near',[1,3,6,7,8,11]),('even',fins['positions'])]:
        study+=render('fin_coarse_'+name,'layout_'+name,'coarse_'+name,'assembly cell-vertical sheets',
                dict(positions=places,insert_width_mm=1.),dict(**paper,Tcell=[290.,345.]))
    thick=render('fin_fine_thick4','thick','fine_thick4',FINS,
             dict(positions=fins['positions'],insert_width_mm=4.),
             dict(Tplate=[294.5,298.5],Tfluid=[293.15,298.15],heat_flux=[-500.,20000.],
                  Tcell=[290.,310.],Tsurface=[305.5,307.5],Tpkviz=[305.5,307.5],
                  direct_flux=[-600.,-250.],foot_flux=[25000.,50000.]),True)
    eight=render('fin_fine_eight','eight','fine_eight',
             'assembly cell-vertical sheets plate-cover wall-q wall-t temperature-mid plate-through',
             dict(positions=[1,2,4,5,7,8,10,11],insert_width_mm=3.),
             dict(Tplate=[294.5,298.5],Tfluid=[293.15,298.15],heat_flux=[-500.,20000.],Tcell=[290.,310.]),True)
    # Use a common range across all three graded layouts at each mass.
    light=dict(Tplate=[294.,299.],Tfluid=[293.15,299.],heat_flux=[-500.,18500.],
               Tcell=[290.,330.],Tsurface=[321.,327.],Tpkviz=[321.,327.],
               direct_flux=[-1150.,-450.],foot_flux=[80000.,135000.])
    heavy=dict(Tplate=[294.,299.],Tfluid=[293.15,299.],heat_flux=[-500.,22500.],
               Tcell=[290.,310.],Tsurface=[304.,309.],Tpkviz=[304.,309.],
               direct_flux=[-700.,-200.],foot_flux=[20000.,55000.])
    def graded(tag, widths):
        total=round(sum(widths),6)
        assert total in (6.,24.) and len(widths)==6
        return render('fin_fine_'+tag,tag,'fine_'+tag,FINS,
                     dict(positions=fins['positions'],insert_width_mm=widths),
                     light if total==6. else heavy,True)
    write('joint_images',graded('joint1',[.85,1.10,1.05,1.05,1.05,.90])
                        +graded('joint4',[3.6,4.0,4.4,4.2,4.0,3.8]))
    write('target_images',graded('tailored1',[.90,1.05,1.05,1.00,1.15,.85])
                         +graded('balanced1',[.85,1.05,1.10,1.05,1.10,.85])
                         +graded('tailored4',[3.8,3.8,4.4,4.0,4.2,3.8])
                         +graded('balanced4',[3.4,4.0,4.4,4.4,4.2,3.6]))
    write('eight_images',eight)
    write('fine_details',refine+lam)
    write('layout_images',study)
    write('sheet_images',sheet)
    write('heavy_images',thick)
    if '--combine' in sys.argv:
        # Regenerated from named constituent studies. Never start a solver from here.
        series=[x for tag in ['thickness','count_trial','medium4'] for x in readj(W/(tag+'.json'))]
        series+=refine+lam+sheet
        # Export the thick-sheet views in a later session with limits selected from the actual field.
        series+=readj(W/'loads.json')+study+readj(W/'thick_endpoint.json')
        assert len(set(it['job'] for it in series))==len(series)
        write('series2',series)
if __name__=='__main__':plans()