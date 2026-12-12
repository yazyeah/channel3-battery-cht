'use strict'
const operatingFields={
 Tarea_K:['Mean liquid temperature','K',4,'heat','Area mean over a coolant section. This average differs from the mass-weighted outlet temperature.'],
 Twall_K:['Wetted wall temperature','K',4,'wall','Area mean over the faces in one wall ring.'],
 flux_mean_W_m2:['Heat flux into the coolant','kW/m²',4,'flux','Heat entering through each ring divided by the area of that ring.'],
 Umax_m_s:['Maximum speed','m/s',5,'flow','Largest cell-centre speed in a coolant section.'],
 Ucross_rms:['RMS transverse speed','m/s',5,'flow','Root mean square of the two velocity components normal to the centreline, weighted by section area.'],
 p_area_Pa:['Mean static gauge pressure','Pa',3,'pressure','Area-weighted static pressure in a section, relative to the operating pressure.'],
 shear_mean_Pa:['Mean wall shear stress','Pa',4,'flow','Mean magnitude of the wall shear stress on each ring, weighted by wetted area.'],
 yplus:['Area-averaged wall y⁺','',4,'yp','Area-weighted mean over each wall ring.'],
 base_K:['Temperature on the stack side','K',4,'heat','Temperature on each bottom face of a cell or spreader. In the cases with a resistive bond this is the warmer side of the foot.'],
 base_flux:['Heat flux into the plate','kW/m²',4,'flux','Face heat rate divided by the contact area. Positive values denote heat leaving the stack.']
}
let opState=null
function opGeometry(data,reference,isBase){
 const points=[],info=[]
 function point(x,y){points.push(x*4,(79-y)*4,0)}
 if(isBase){
  const {x,y,labels}=reference
  for(let i=1;i<x.length;i++)for(let j=1;j<y.length;j++){
   point(x[i-1],y[j-1]);point(x[i],y[j-1]);point(x[i],y[j]);point(x[i-1],y[j])
   const label=labels[i-1]
   info.push({x:(x[i-1]+x[i])/2,y:(y[j-1]+y[j])/2,
    label:label?'Cell '+label:'Sheet in gap '+(labels[i-2]||labels[i-3]),area:(x[i]-x[i-1])*(y[j]-y[j-1])})
  }
 }else{
  function wall(p,side){point(p[0]-side*5*p[3],p[1]+side*5*p[2])}
  data.paths.forEach((path,b)=>{
   for(let j=1;j<path.length;j++){
    const a=path[j-1],c=path[j]
    wall(a,1);wall(c,1);wall(c,-1);wall(a,-1)
    info.push({x:(a[0]+c[0])/2,y:(a[1]+c[1])/2,label:'Passage '+'ABC'[b]+' · '+j})
   }
  })
 }
 return {points,info}
}
function opExtract(data,index,scalars,geometry,key){
 const rings=data.paths.reduce((s,p)=>s+p.length-1,0)
 const kind=data.columns.indexOf(key)
 if(kind<0&&!['base_K','base_flux'].includes(key))throw Error('Unknown operating field')
 const n=geometry.info.length
 const start=index.offset+(kind>=0?kind*rings:data.columns.length*rings+(key==='base_flux'?n:0))
 const values=scalars.slice(start,start+n)
 if(values.length!==n)throw Error('Incomplete operating field')
 if(key==='base_flux')values.forEach((x,i)=>{values[i]=x*1000/geometry.info[i].area})
 if(key==='flux_mean_W_m2')values.forEach((x,i)=>{values[i]=x*.001})
 return values
}
function opRows(fields){
 return fields.map(([label,a,b,d])=>{
   const delta=b-a
   return '<tr><th scope="row">'+label+'</th><td>'+fmt(a,d)+'</td><td>'+fmt(b,d)+'</td><td>'+
          (Number(delta.toFixed(d))>0?'+':'')+fmt(delta,d)+'</td></tr>'
 }).join('')
}
function opTotals(a,b){
 const rows=[['Flow (L/min)','flow_lmin',4],['Pressure drop (Pa)','pdrop',3],
  ['Hydraulic power (mW)','power_mW',4],['Mixed outlet (K)','Tmix',4],
  ['Heat to coolant (W)','qfluid',3],['Net heat to air (W)','qext',3],['Peak plate (K)','t_pla_max',3],
  ['Peak cell (K)','t_peak',3],['Range of cell means (K)','mean_spread',4]]
 $('opValues').innerHTML=opRows(rows.map(([title,key,d])=>[title,a[key],b[key],d]))
 const passages=[]
 for(let j=0;j<3;j++)for(const [label,key,d] of [['outlet (K)','Tout',4],['wall heat (W)','Qwall',3],['drop (Pa)','pdrop',3]]){
  passages.push(['Passage '+'ABC'[j]+' · '+label,a.branches[j][key],b.branches[j][key],d])
 }
 $('opPassage').innerHTML=opRows(passages)
}
function opDescription(a,group){
 if(group.family==='contact')return a.sheet+' mm · '+(a.resistance?'R″ = 10⁻⁴ m² K/W':'Perfect contact')
 if(group.family==='direction'){
   const letters=a.reverse.toUpperCase().split('').join(', ')
   return letters?'Bottom inlets · '+letters:'All inlets above'
 }
 if(group.title==='Cooler air')return 'Air at '+fmt(a.ambient,2)+' K'
 if(group.title==='Viscosity ratio of one')return 'μₜ / μ = '+a.ratio
 return fmt(a.U,3)+' m/s per inlet'
}
function opRender(){
 const data=D.operating,raw=get('operating')
 const group=data.groups[Number($('opCase').value)]
 const a=data.cases[group.baseline],b=data.cases[group.test]
 const key=$('opVar').value,isBase=key.startsWith('base_')
 const [name,unit,d,pal,help]=operatingFields[key]
 const geometry=opGeometry(data,a,isBase)
 const A=opExtract(data,a,raw,geometry,key),B=opExtract(data,b,raw,geometry,key)
 const C=Float64Array.from(B,(x,i)=>x-A[i])
 const la=extrema(A),lb=extrema(B),lc=extrema(C)
 const limits=[Math.min(la[0],lb[0]),Math.max(la[1],lb[1])]
 if(limits[0]===limits[1])limits[1]+=1
 const scale=Math.max(Math.abs(lc[0]),Math.abs(lc[1]),.0002)
 F.op=[name,unit,...limits,d,pal,0]
 F.opChange=['Change in '+name.toLowerCase(),unit,-scale,scale,d,'sign',0]
 const delta=opState.delta
 const active=delta?C:B
 $('opHeadline').textContent=isBase?'Stack footprint':'Passage maps'
 $('opNameA').textContent='A. '+(group.family==='contact'?'Perfect bond':'Reference')
 $('opNameB').textContent=delta?'B − A. Change':'B. '+group.title
 $('opDetailA').textContent=opDescription(a,group)
 $('opDetailB').textContent=opDescription(b,group)
 $('opFull').setAttribute('aria-pressed',!delta)
 $('opDelta').setAttribute('aria-pressed',delta)
 $('opExplain').innerHTML='<strong>'+name+'.</strong> '+help+
  (isBase?' Each rectangle corresponds to one contact face. The view spans the original plate.':
   ' Each coloured strip represents one cross-section or wall ring. The passage width shows the nominal 10 mm bore.')+
  ' Point to either map or use the arrow keys on it to sample both solutions.'+
  (delta?' Blue denotes a reduction and red an increase.':'')+
  (delta&&Math.max(Math.abs(lc[0]),Math.abs(lc[1]))<.0002?' The maps agree to within 0.0002 '+unit+' at every point.':'')
 legend('opKeyA','op')
 legend('opKeyB',delta?'opChange':'op')
 opTotals(a,b)
 if(opState.isBase!==isBase)opState.select=null
 opState.isBase=isBase
 const canvas=$('opMapA'),other=$('opMapB')
 const hitA=paint(canvas,geometry.points,A,'op')
 const hitB=paint(other,geometry.points,active,delta?'opChange':'op')
 function read(index){
   if(index<0||index>=geometry.info.length)return
   const pt=geometry.info[index]
   opState.select=index
   $('opWhere').textContent=pt.label+'   ·   x = '+fmt(pt.x,2)+' mm, y = '+fmt(pt.y,2)+' mm'
   $('opRead').textContent='A   '+fmt(A[index],d)+'   /   B   '+fmt(B[index],d)+'   /   Δ   '+fmt(C[index],d)+' '+unit
   for(const tag of ['A','B']){
     const marker=$('opMark'+tag)
     marker.style.left=(pt.x/366*100)+'%'
     marker.style.top=((79-pt.y)/158*100)+'%'
   }
 }
 for(const [el,hit] of [[canvas,hitA],[other,hitB]]){
  el.onpointerdown=el.onpointermove=e=>read(hit(...xy(el,e)))
  el.onkeydown=e=>{
   const step=isBase?a.y.length-1:1
   const moves={ArrowRight:step,ArrowLeft:-step,ArrowUp:1,ArrowDown:-1}
   if(e.key in moves){
    e.preventDefault()
    read(clamp(opState.select+moves[e.key],0,A.length-1))
   }
  }
 }
 let best=0
 for(let i=1;i<C.length;i++)if(Math.abs(C[i])>Math.abs(C[best]))best=i
 read(opState.select??best)
 opState.view={A,B,C,geometry,hitA,hitB}
}
function showOperating(){
 if(!opState){
  opState={delta:false,select:null}
  const menu=$('opCase')
  D.operating.groups.forEach((g,i)=>menu.add(new Option(g.title,String(i))))
  menu.onchange=$('opVar').onchange=()=>{opState.select=null;opRender()}
  $('opFull').onclick=()=>{opState.delta=false;opRender()}
  $('opDelta').onclick=()=>{opState.delta=true;opRender()}
 }
 opRender()
}
