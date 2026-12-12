"""Evaluate each table value twice, cross-check units, and remap fields by geometry."""
from pathlib import Path
import numpy as np
import json, csv, hashlib, math, sys
from cff import Pair, ascii_data, align_mesh, read_field
from geometry import ROOT, BRANCHES
from model import exposed_zones,fin_width,sheet_widths

def write(path,data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False,default=lambda x:x.tolist()),encoding='utf-8')
def table(path,rows):
    with path.open('w',encoding='utf-8',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys())
        wr.writeheader()
        wr.writerows(rows)

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):
            h.update(chunk)
    return h.hexdigest()

def readj(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def difference(label,x,y,atol,report):
    x,y=float(x),float(y)
    report.append(dict(metric=label,direct=x,integrated=y,absolute_error=abs(x-y),tolerance=atol,pass_check=abs(x-y)<=atol))
    if abs(x-y)>atol:print('FAIL',label,x,y,x-y,'vs',atol,flush=True)

def audit(job,full=True):
    wd=ROOT/'work'/job
    out=ROOT/'results'/job
    out.mkdir(parents=True,exist_ok=True)
    cfg=readj(wd/'config.json')
    EXT=exposed_zones(cfg)
    added=fin_width(cfg)
    met=readj(wd/'metrics.json')
    hist=readj(wd/'history.json')
    rr=np.array(readj(wd/'residual_history.json'))
    # Repeated headers on block boundaries may echo the last point.
    rr=rr[np.unique(rr[:,0],return_index=True)[1]]
    mesh=cfg['mesh']
    mp=ROOT/'work/mesh'/mesh
    grid=readj(mp.with_suffix('.json'))
    assert grid.get('positions',[])==cfg.get('positions',[])
    if added: assert cfg.get('insert_width_mm',1.)==grid['insert_width_mm']
    case=wd/(cfg.get('name','Channel3')+'.cas.h5')
    props=readj(wd/'materials.json')
    vel=cfg.get('velocities',[.128]*3)
    fluid=props['fluid']['eg50']
    density=fluid['density']['value']
    cp=fluid['specific_heat']['value']
    source=readj(wd/'source.json')['terms']['energy'][0]['value']
    h=cfg.get('h',5.)
    Tin=cfg.get('Tin',293.15)
    ht=cfg.get('h_top',h)
    Ta=cfg.get('ambient',300.)
    other=cfg.get('h_other',h)
    assert np.allclose([density,cp,fluid['viscosity']['value'],fluid['thermal_conductivity']['value']],[1073.55,3281,.00208,.38],atol=1e-12)
    battery=props['solid']['lfp']
    assert battery['thermal_conductivity']['option']=='orthotropic'
    for j,k in enumerate([14.9,14.9,cfg.get('kz',.9)]):
        assert battery['thermal_conductivity']['orthotropic']['conductivity_'+str(j)]['value']==k
    rows=[]
    M={}
    def chk(n,a,b,t):difference(n,a,b,t,rows)
    chk('cell volume / m3',met['volume']['cells'],12*.148*.028*.115,1e-12)
    Q=.148*.028*.115*12*source
    chk('source / W',Q,met['volume']['cells']*source,1e-9)
    contacts=readj(wd/'area_checks.json')
    chk('cell contact / m2',contacts['Contact'],12*.028*.148,1e-11)
    chk('exposed plate / m2',contacts['Exposed'],.366*.158-(.336+added)*.148,1e-11)
    chk('full plate / m2',contacts['Deck'],.366*.158,1e-11)
    branch=[]
    M.update(n=grid['cells'],nodes=grid['nodes'],fluid_n=sum(grid['zones']['coolant-'+k]['count'] for k in BRANCHES),iterations=rr[-1,0],
             t_peak=met['temp_max']['cells'],t_min=met['temp_min']['cells'],t_mean=met['temp_mean']['cells'],
             t_pla_max=max(met['temp_max'][k] for k in ['aluminium','cap']),t_pla_min=min(met['temp_min'][k] for k in ['aluminium','cap']),
             t_fl_max=max(met['temp_max']['coolant-'+k] for k in BRANCHES),qgen=Q,
             t_pla_mean=np.average([met['temp_mean'][k] for k in ['aluminium','cap']],weights=[met['volume'][k] for k in ['aluminium','cap']]),
             vmax=met['vmax']['Net'],qcontact=-met['contact_Q']['cell-base'],yplus=met.get('yplus',{}).get('Net'),ymax=met.get('yplus_max',{}).get('Net'))
    M['cell_span']=M['t_peak']-M['t_min']
    M['qdirect']=M['qcontact']
    if added:
        M['qfin']=met['fin_Q']['fin-foot']
        M['qcontact']+=M['qfin']
        M['fin_mass']=met['volume']['spreaders']*2698.
        chk('added mass',M['fin_mass'],added*.148*.115*2698.,1e-10)
        chk('fin heat balance',-met['fin_Q']['cell-fin']+met['heat']['fin-top']+met['heat']['fin-flank'],M['qfin'],.001)
    M['rmax']=max(rr[-1,1:])
    M['renergy']=rr[-1,5]
    M['rmom']=max(rr[-1,2:5])
    M['rcont']=rr[-1,1]
    M['qext']=-sum(met['heat'][x] for x in EXT)
    M['qambient_cells']=-sum(met['heat'][x] for x in EXT if x.startswith(('cell-','fin-')))
    M['qambient_plate']=M['qext']-M['qambient_cells']
    M['qfluid']=-sum(met['heat'][x] for x in met['inlets']+met['outlets'])
    M['imbalance']=Q-M['qfluid']-M['qext']
    M['heat_rel']=abs(M['imbalance'])/Q
    M['mdot']=sum(met['mass'][x] for x in met['inlets'])
    M['mass_rel']=abs(met['mass']['Net'])/M['mdot']
    M['frac_fluid']=M['qfluid']/Q
    M['contact_fraction']=M['qcontact']/Q
    M['flow_lmin']=M['mdot']/density*60000.
    chk('net heat / W',met['heat']['Net'],M['imbalance'],1.e-8)
    chk('cell heat balance / W',Q,M['qcontact']+M['qambient_cells'],.001)
    chk('plate heat balance / W',M['qcontact'],M['qfluid']+M['qambient_plate'],.001)
    chk('join balance / W',0.,sum(v for k,v in met['join_Q'].items() if k!='Net'),.001)
    chk('contact two sides / W',0.,met['contact_Q']['cell-base']+met['contact_Q']['cell-base-shadow'],.001)
    chk('flow through ports / kg s-1',M['mdot'],math.pi*.005**2*density*sum(vel),1e-10)
    with Pair(case) as c:
        fields={}
        # In this release the built-in derived total pressure at ports uses the
        # adjacent control volumes. Keep explicit face values separately.
        nf=M['fluid_n']
        ftotal={}
        adjacent=read_field(c.sol['cells'],'P',0,nf)
        for q in 'UVW':
            adjacent+=.5*density*read_field(c.sol['cells'],q,0,nf)**2
        for k in EXT+['cell-base']+met['inlets']+met['outlets']+['pipe-'+i for i in BRANCHES]:
            fv=c.face_values(k)
            fields[k]=fv
            chk(k+' face area',met['area'][k],fv['A'].sum(),1.e-10)
            if k in EXT:
                hc=ht if k=='cell-top' else other
                env=hc*np.sum(fv['A']*(Ta-fv['T']))
                # Convection uses wall-face temperature. The integral has the Fluent sign, positive inward.
                chk(k+' Robin / W',met['heat'][k],env,1.e-4)
                chk(k+' reported Q / W',met['heat'][k],fv['Q'].sum(),1.e-8)
            if k.startswith(('inlet','outlet')):
                chk(k+' port enthalpy / W',met['heat'][k],fv['Q'].sum(),1.e-8)
                chk(k+' mass',met['mass'][k],fv['m'].sum(),1.e-11)
                chk(k+' p',met['pressure'][k],np.average(fv['p'],weights=fv['A']),1.e-6)
                chk(k+' Tbulk',met['port_temp'][k],np.average(fv['T'],weights=np.abs(fv['m'])),1.e-6)
                z=c.ft[k]
                ids=c.m['faces/c0/1'][z['start']:z['stop']].astype(int)-1
                chk(k+' C0 stagnation pressure',met['total_pressure'][k],np.average(adjacent[ids],weights=np.abs(fv['m'])),1.e-6)
                uf=np.column_stack([c.face(q,k) for q in 'UVW'])
                ftotal[k]=np.average(fv['p']+.5*density*np.sum(uf**2,axis=1),weights=abs(fv['m']))
                if k in met['inlets']:
                    chk(k+' U inlet',np.linalg.norm(uf,axis=1).mean(),vel[met['inlets'].index(k)],1.e-11)
            if k.startswith('pipe-'):
                chk(k+' wall Q / W',met['pipe_Q'][k],fv['Q'].sum(),1.e-8)
                if 'yp' in fv and 'yplus' in met:
                    chk(k+' y+ (mean)',met['yplus'][k],np.average(fv['yp'],weights=fv['A']),1.e-6)
                    chk(k+' y+ (max)',met['yplus_max'][k],np.max(fv['yp']),1.e-6)
        M['base_T_avg']=np.average(fields['cell-base']['T'],weights=fields['cell-base']['A'])
        M['top_T_avg']=np.average(fields['cell-top']['T'],weights=fields['cell-top']['A'])
        M['base_T_min']=fields['cell-base']['T'].min()
        M['base_T_max']=fields['cell-base']['T'].max()
        M['top_T_max']=fields['cell-top']['T'].max()
        M['ext_area']=sum(fields[k]['A'].sum() for k in EXT)
        del adjacent
        chk('total exterior / m2',M['ext_area'],2*(.366*.158+.015*(.366+.158)+.115*(.336+added+.148))-6*math.pi*.005**2,1e-10)
        for i,k in enumerate(BRANCHES):
            inn,outlet=met['inlets'][i],met['outlets'][i]
            f='coolant-'+k
            pipe='pipe-'+k
            dP=met['pressure'][inn]-met['pressure'][outlet]
            dtP=met['total_pressure'][inn]-met['total_pressure'][outlet]
            mdot=met['mass'][inn]
            q=-(met['heat'][inn]+met['heat'][outlet])
            tout=met['port_temp'][outlet]
            qcp=mdot*cp*(tout-Tin)
            qw=met['pipe_Q'][pipe]
            area=fields[pipe]['A'].sum()
            wrong=np.sum(fields[outlet]['m']>0)
            b=dict(branch=k.upper(),length_mm=grid['profiles'][k]['stations_mm'][-1],mdot=mdot,Tin=Tin,Tout=tout,bulk_rise=tout-Tin,
                   Uin=vel[i],speed_max=met['vmax'][f],Tmax=met['temp_max'][f],Tmean=met['temp_mean'][f],Tmin=met['temp_min'][f],
                   pdrop=dP,total_drop=dtP,face_total_drop=ftotal[inn]-ftotal[outlet],
                   power_mW=1e3*dP*mdot/density,dissipation_mW=1e3*dtP*mdot/density,
                   Q=q,Qwall=qw,Qcp=qcp,area=area,wall_flux=qw/area,wall_T_avg=met['solid_surface_T'][pipe],
                   yplus=met.get('yplus',{}).get(pipe),ymax=met.get('yplus_max',{}).get(pipe),
                   imbalance=abs(mdot+met['mass'][outlet])/mdot,backflow_faces=int(wrong),outlet_n=len(fields[outlet]['m']))
            chk(f+' thermal flux / W',q,qw,1e-3)
            # The temperature-rise approximation omits diffusive flux at the inlet.
            chk(f+' sensible heat cross-check / W',q,qcp,.01)
            chk(f+' flow balance',mdot,-met['mass'][outlet],2.e-8)
            branch.append(b)
        M['Tmix']=np.average([b['Tout'] for b in branch],weights=[b['mdot'] for b in branch])
        M['dTmix']=M['Tmix']-Tin
        for key in ['pdrop','total_drop','face_total_drop']:
            M[key]=np.average([b[key] for b in branch],weights=[b['mdot'] for b in branch])
        for key in ['power_mW','dissipation_mW','backflow_faces']:
            M[key]=sum(b[key] for b in branch)
        chk('hydraulic power / mW',M['power_mW'],M['pdrop']*M['mdot']/density*1000,1e-10)
        M['mass_rel_worst']=max(b['imbalance'] for b in branch)
        M['qcp']=sum(b['Qcp'] for b in branch)
        if full:
            D=ascii_data(wd/'fields.csv')
            perm,pa,bench=align_mesh(c,mp.with_suffix('.npz'),D)
            write(out/'field_match.json',bench)
            df=D.iloc[pa].reset_index(drop=True)
            zone=df['cell-zone'].to_numpy().astype(np.int8)
            vol=df['cell-volume'].to_numpy()
            # Exact double precision for reported maxima and colour data.
            T=read_field(c.sol['cells'],'T',0,c.nc)[perm]
            fluid_n=M['fluid_n']
            p=read_field(c.sol['cells'],'P',0,fluid_n)[perm[:fluid_n]]
            vel3=np.stack([read_field(c.sol['cells'],k,0,fluid_n)[perm[:fluid_n]] for k in 'UVW'],axis=1)
            velnorm=np.linalg.norm(vel3,axis=1)
            xyz=df[['x-coordinate','y-coordinate','z-coordinate']].to_numpy()*1000.
            oq=df['orthogonal-quality'].to_numpy()
            skew=df['cell-equiangle-skew'].to_numpy()
            assert (vol>0).all() and (oq>0).all()
            M.update(min_oq=oq.min(),min_oq_f=oq[:fluid_n].min(),mean_oq_f=oq[:fluid_n].mean(),
                     skew_max=skew.max(),skew_f_max=skew[:fluid_n].max(),mean_oq=oq.mean())
            for key,info in c.ct.items():
                mask=zone==info['id']
                chk(key+' bulk volume',met['volume'][key],vol[mask].sum(),5.e-10)
                chk(key+' volume T',met['temp_mean'][key],np.average(T[mask],weights=vol[mask]),1.e-7)
                chk(key+' maximum T',met['temp_max'][key],T[mask].max(),1.e-8)
                chk(key+' minimum T',met['temp_min'][key],T[mask].min(),1.e-8)
                if key.startswith('coolant'):
                    chk(key+' peak speed',met['vmax'][key],velnorm[mask[:fluid_n]].max(),1.e-8)
            M['hotspot_mm']=xyz[T.argmax()].tolist()
            M['peak_speed_mm']=xyz[velnorm.argmax()].tolist()
            ix=zone==5
            widths=sheet_widths(cfg.get('positions',[]),cfg.get('insert_width_mm',1.))
            centres=np.array([29.+28*i-500.*added+sum(w for k,w in widths.items() if k<=i) for i in range(12)])
            j=np.abs(xyz[ix,0,None]-centres).argmin(axis=1)
            assert j.min()==0 and j.max()==11
            module=[]
            for i in range(12):
                m=j==i
                sub=T[ix][m]
                weights=vol[ix][m]
                chk('cell %02d generation / W'%(i+1),Q/12.,source*weights.sum(),1.e-7)
                mod=dict(cell=i+1,xcentre=centres[i],T_min=sub.min(),T_max=sub.max(),T_mean=np.average(sub,weights=weights),
                         span=sub.max()-sub.min(),T_max_z=xyz[ix][m][sub.argmax(),2],T_max_y=xyz[ix][m][sub.argmax(),1])
                mask=np.abs(fields['cell-base']['x'][:,0]*1000-centres[i])<=14.+1.e-8
                mod['Q_bottom']=-fields['cell-base']['Q'][mask].sum()
                mod['T_bottom']=np.average(fields['cell-base']['T'][mask],weights=fields['cell-base']['A'][mask])
                module.append(mod)
            M['mean_spread']=float(np.ptp([z['T_mean'] for z in module]))
            M['peak_spread']=float(np.ptp([z['T_max'] for z in module]))
            M['hottest_cell']=int(1+np.argmax([z['T_max'] for z in module]))
            M['hot_fraction']=float(np.sum(vol[ix&(T>373.15)])/np.sum(vol[ix]))
            chk('sum bottom heat',M['qdirect'],sum(z['Q_bottom'] for z in module),1.e-8)
            chk('sum of cell means',M['t_mean'],np.mean([z['T_mean'] for z in module]),1.e-6)
            table(out/'cell_summary.csv',module)
            fieldmap=dict(xyz=xyz,zone=zone,vol=vol,T=T,p=p,vel=vel3,oq=oq,skew=skew,source_id=perm,ascii_id=pa)
            for col,name in [('viscosity-turb','mut'),('turb-kinetic-energy','k')]:
                if col in df.columns:
                    fieldmap[name]=df[col].values[:fluid_n]
            np.savez(wd/'mapped.npz',**fieldmap)
            np.savez(wd/'walls.npz',**{key+'__'+q:x for key,d in fields.items() for q,x in d.items()})
        M['mass_balance_percent']=M['mass_rel']*100.
        M['heat_balance_percent']=M['heat_rel']*100.
        M['stability_T']=np.ptp([z['values']['temp_max']['cells'] for z in hist[-3:]])
        M['stability_pressure']=np.ptp([np.mean([z['values']['pressure'][x] for x in met['inlets']]) for z in hist[-3:]])
        M['stability_Tout']=np.ptp([np.mean([z['values']['port_temp'][x] for x in met['outlets']]) for z in hist[-3:]])
        M['tests_failed']=sum(not x['pass_check'] for x in rows)
        table(out/'checks.csv',rows)
        table(out/'branches.csv',branch)
        write(out/'summary.json',M)
        np.savetxt(out/'residuals.csv',rr,delimiter=',',comments='',header='iteration,continuity,u,v,w,energy'+(',k,omega' if rr.shape[1]==8 else ''),fmt='%.11g')
        write(out/'hashes.json',{p.name:sha(p) for p in [c.case,Path(c.data.filename),wd/'fields.csv',wd/'metrics.json',wd/'config.json',mp.with_suffix('.msh')] if p.exists()})
        print(job,'audit failures',M['tests_failed'],'of',len(rows),'peak',M['t_peak'],'mean dp',M['pdrop'],'E rel',M['heat_rel'])
        if M['tests_failed']:raise ValueError('Resolve differences in '+str(out))
        return M
if __name__=='__main__':
    for name in sys.argv[1:]:audit(name)
