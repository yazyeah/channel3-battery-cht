'use strict';
const $=id=>document.getElementById(id)
const list=x=>Array.from(document.querySelectorAll(x))
const D=JSON.parse($('dataset').textContent),M=D.metrics
const arrays={}
const files=Object.create(null)
const tasks=Object.create(null)
const local=!D.external
const pages=['overview','guide','assembly','flow','surface','cells','sampling','original']
if($('design'))pages.push('design')
if($('performance')&&D.comparison){pages.push('performance');$('toPerf').hidden=false}
if($('contact'))pages.push('contact')
if($('reverse'))pages.push('reverse')
if($('outlets')&&D.outlets){pages.push('outlets');$('toOutlets').hidden=false}
if($('conditions')&&D.operating?.groups?.length){pages.push('conditions');$('toConditions').hidden=false}
if($('plate'))pages.push('plate')
if($('gauges')&&D.gauges?.length){pages.push('gauges');$('toGauges').hidden=false}
// Each scale maps the full numerical interval onto a legible part of a perceptual colour map.
for(const [key,source] of Object.entries(D.palettes)){
 const pal=['wall','flow','pressure'].includes(key)?[...source].reverse():source
 const lo=key==='wall'?46:key==='yp'?33:37
 D.palettes[key]=pal.map((_,i)=>pal[Math.round(lo+(255-lo)*i/255)])
}
D.palettes.sign=D.signColours
function unpack(k,buf){
 const kind=k==='planIDs'?Uint32Array:Float64Array
 return new kind(buf)
}
function get(k){
 if(!arrays[k]){
  if(!local)throw Error('Missing field '+k)
  const s=atob($('arr_'+k).textContent),buf=new Uint8Array(s.length)
  for(let i=0;i<s.length;i++)buf[i]=s.charCodeAt(i)
  arrays[k]=unpack(k,buf.buffer)
 }
 return arrays[k]
}
async function checkBytes(buf,entry){
 if(buf.byteLength!==entry.bytes)throw Error('Unexpected file size. Please reload.')
 if(globalThis.crypto?.subtle){
  const bytes=new Uint8Array(await crypto.subtle.digest('SHA-256',buf))
  const hex=Array.from(bytes,x=>x.toString(16).padStart(2,'0')).join('')
  if(hex!==entry.sha256)throw Error('Data checksum mismatch. Please reload.')
 }
}
async function readData(entry){
 const reply=await fetch(entry.url,{credentials:'omit'})
 if(!reply.ok)throw Error('Could not load '+entry.url+' ('+reply.status+').')
 let buffer
 if(entry.gzip){
  if(!('DecompressionStream'in window))throw Error('Open the standalone edition or update your browser to explore these fields.')
  const stream=reply.body.pipeThrough(new DecompressionStream('gzip'))
  buffer=await new Response(stream).arrayBuffer()
 }else buffer=await reply.arrayBuffer()
 await checkBytes(buffer,entry)
 return buffer
}
function need(k){
 if(local||arrays[k]||files[k])return Promise.resolve()
 if(!tasks[k])tasks[k]=readData(D.external[k]).then(buffer=>{
  if(k.startsWith('pic_'))files[k]=URL.createObjectURL(new Blob([buffer],{type:'image/png'}))
  else arrays[k]=unpack(k,buffer)
 }).finally(()=>delete tasks[k])
 return tasks[k]
}
const F={
 metal:['Temperature','K',293.1,296.3,3,'wall',293.15],
 normal:['Velocity along the passage','m/s',-.06,.26,4,'sign',0],
 speed:['Speed','m/s',0,.26,4,'heat',0],
 p:['Static gauge pressure','Pa',-12,116,2,'pressure',0],
 t:['Coolant temperature','K',293.1,296.3,3,'wall',293.15],
 wt:['Wetted wall temperature','K',294.2,296.3,3,'wall',293.15],
 q:['Heat flux into the coolant','kW/m²',-.5,13,3,'flux',0],
 yp:['Wall y⁺','',0,.50,4,'yp',0],
 shear:['Wall shear stress','Pa',0,2.1,4,'flow',0],
 exterior:['Exterior temperature','K',290,390,2,'heat',293.15],
 solid:['Cell temperature','K',295,385,2,'heat',293.15]
}
function clamp(n,lo,hi){return Math.max(lo,Math.min(n,hi))}
function fmt(x,d=2){const q=Number(x).toFixed(d);return (+q===0?q.replace('-',''):q).replace('-','−')}
function info(x,k){let f=F[k];return fmt(x+f[6],f[4])+(f[1]?' '+f[1]:'')}
function legend(id,key,limits){
 let f=F[key],lo=limits?limits[0]:f[2],hi=limits?limits[1]:f[3]
 const pal=D.palettes[f[5]]
 const bar=pal.map((v,i)=>'rgb('+v.join(',')+')').join(',')
 const label=f[0]+(f[1]?' ('+f[1]+')':'')
 let ticks=[]
 for(let i=0;i<=4;i++){
  const x=lo+i*(hi-lo)/4
  ticks.push('<span>'+fmt(x,4).replace(/(\.\d*?[1-9])0+$|\.0+$/,'$1')+'</span>')
 }
 $(id).innerHTML='<div class="unit">'+label+'</div><div class="chip" style="background:linear-gradient(90deg,'+bar+')"></div><div class="ticks">'+ticks.join('')+'</div>'
}
function values(id,items){
 $(id).innerHTML=items.map(([s,v])=>'<div><span>'+s+'</span><b>'+v+'</b></div>').join('')
}
function extrema(arr,start=0,len=arr.length){
 let a=Infinity,b=-Infinity
 for(let i=start;i<start+len;i++){a=Math.min(a,arr[i]);b=Math.max(b,arr[i])}
 return [a,b]
}
function xy(c,e){
 const r=c.getBoundingClientRect(),m=Math.min(r.width/c.width,r.height/c.height)
 return [(e.clientX-r.x-r.width/2)/m+c.width/2,(e.clientY-r.y-r.height/2)/m+c.height/2]
}
function paint(canvas,pts,scalar,field,index,offset=0,limits=null,region=null){
 // Flat-shaded finite-volume polygons, with per-pixel depth testing for three-dimensional faces.
 const w=canvas.width,h=canvas.height,context=canvas.getContext('2d')
 const image=context.createImageData(w,h),rgb=image.data
 const depth=new Float32Array(w*h),face=new Int32Array(w*h)
 const f=F[field],lo=(limits?limits[0]:f[2])-f[6],span=(limits?limits[1]:f[3])-(limits?limits[0]:f[2])
 const palette=D.palettes[f[5]]
 depth.fill(-Infinity);face.fill(-1)
 function triangle(a,b,c,r,g,bl,k){
  const x0=pts[a],y0=pts[a+1],z0=pts[a+2],x1=pts[b],y1=pts[b+1],x2=pts[c],y2=pts[c+1]
  const u=x1-x0,v=y1-y0,s=x2-x0,t=y2-y0,det=u*t-s*v
  if(Math.abs(det)<1e-8)return
  const xmin=Math.max(0,Math.ceil(Math.min(x0,x1,x2)-.50001)),xmax=Math.min(w-1,Math.floor(Math.max(x0,x1,x2)-.49999))
  const ymin=Math.max(0,Math.ceil(Math.min(y0,y1,y2)-.50001)),ymax=Math.min(h-1,Math.floor(Math.max(y0,y1,y2)-.49999))
  const dz1=pts[b+2]-z0,dz2=pts[c+2]-z0
  for(let y=ymin;y<=ymax;y++){
   const dy=y+.5-y0
   for(let x=xmin;x<=xmax;x++){
    const dx=x+.5-x0
    const i=(dx*t-dy*s)/det,j=(dy*u-dx*v)/det
    if(i< -1e-6||j< -1e-6||i+j>1.000001)continue
    const p=y*w+x,z=z0+dz1*i+dz2*j
    if(z<depth[p])continue
    depth[p]=z;face[p]=k
    const a=4*p
    rgb[a]=r;rgb[a+1]=g;rgb[a+2]=bl;rgb[a+3]=255
   }
  }
 }
 for(let k=0,i=0;i<pts.length;k++,i+=12){
  const ix=index?index[k]:k+offset
  const value=scalar[ix]
  const tone=field==='normal' ? .5+.5*value/(value<0?-lo:lo+span) : (value-lo)/span
  const cc=palette[clamp(Math.round(255*tone),0,255)]
  triangle(i,i+3,i+6,cc[0],cc[1],cc[2],k)
  triangle(i,i+6,i+9,cc[0],cc[1],cc[2],k)
 }
 if(region){
  // Mark only seams between visible polygons. The depth buffer excludes
  // edges behind solid material and leaves the probe index unchanged.
  for(let y=0;y<h-1;y++)for(let x=0;x<w-1;x++){
   const p=y*w+x,j=face[p],right=face[p+1],below=face[p+w]
   if(j<0)continue
   const tag=region[j],rt=right>=0?region[right]:tag,bt=below>=0?region[below]:tag
   if(tag===rt&&tag===bt)continue
   const fold=(tag>>4)!==(rt>>4)||(tag>>4)!==(bt>>4)
   for(let q=0;q<3;q++){
    const a=p*4+q
    rgb[a]=fold?Math.round(.24*rgb[a]+.76*[11,20,29][q]):Math.round(.54*rgb[a]+.46*255)
   }
  }
 }
 context.putImageData(image,0,0)
 return function(x,y){return x<0||x>=w||y<0||y>=h?-1:face[Math.floor(y)*w+Math.floor(x)]}
}
function through(pts,f){
 let out=new Float32Array(pts.length*3/2)
 for(let j=0,i=0;j<pts.length;j+=2,i+=3){const q=f(pts[j],pts[j+1]);out[i]=q[0];out[i+1]=q[1]}
 return out
}
function arrow(ctx,x1,y1,x2,y2,c,w){
 ctx.strokeStyle=c;ctx.lineWidth=w;ctx.lineCap='round';ctx.beginPath()
 ctx.moveTo(x1,y1);ctx.lineTo(x2,y2)
 const alpha=Math.atan2(y2-y1,x2-x1),r=w*2.3
 for(const dx of [-.55,.55]){ctx.moveTo(x2,y2);ctx.lineTo(x2-r*Math.cos(alpha+dx),y2-r*Math.sin(alpha+dx))}
 ctx.stroke()
}
let branch=1,slice=D.bend[2],baseImage,hoverDisc
const plan=$('plan'),disc=$('disc'),flowSelect=$('fluidField')
const planToScreen=(x,y)=>[4*x,4*(79-y)]
function planBase(){
 let pts=through(get('plan'),planToScreen)
 paint(plan,pts,get(flowSelect.value),flowSelect.value,get('planIDs'))
 const ctx=plan.getContext('2d')
 ctx.font='32px "Times New Roman",Times,serif';ctx.fillStyle='#f9f9f9'
 for(let j=0;j<3;j++){
  const z=D.profiles[j].stations[0]
  ctx.fillText(D.profiles[j].k,z[1]*4+27,30)
 }
 baseImage=ctx.getImageData(0,0,plan.width,plan.height)
}
function showBore(){
 const rec=D.profiles[branch],s=rec.stations
 slice=clamp(slice,0,s.length-1)
 const v=s[slice],cx=v[1],cy=v[2],tx=v[3],ty=v[4]
 const sel=flowSelect.value,off=rec.offset+slice*D.per
 let slider=$('position')
 slider.max=s.length-1;slider.value=slice
 $('prev').disabled=slice===0;$('next').disabled=slice===s.length-1
 $('where').textContent=fmt(v[0],1)+' / '+fmt(rec.end,1)+' mm'
 list('#branch button').forEach(b=>b.setAttribute('aria-pressed',+b.dataset.k===branch))
 list('#stations button').forEach((b,i)=>b.setAttribute('aria-pressed',branch===1&&slice===D.bend[i]))
 if(!baseImage)planBase()
 const ctx=plan.getContext('2d')
 ctx.putImageData(baseImage,0,0)
 ctx.save()
 const a=planToScreen(cx-ty*9.2,cy+tx*9.2),b=planToScreen(cx+ty*9.2,cy-tx*9.2)
 ctx.beginPath();ctx.moveTo(...a);ctx.lineTo(...b)
 ctx.strokeStyle='white';ctx.lineWidth=8;ctx.stroke()
 ctx.strokeStyle='#112f3c';ctx.lineWidth=4.7;ctx.stroke()
 const ax=4*cx,ay=4*(79-cy)
 arrow(ctx,ax-20*tx,ay+20*ty,ax+31*tx,ay-31*ty,'white',7.2)
 arrow(ctx,ax-20*tx,ay+20*ty,ax+31*tx,ay-31*ty,'#102e39',4.3)
 ctx.restore()
 const pts=through(get('disc'),(n,z)=>[320+57*n,320-57*z])
 hoverDisc=paint(disc,pts,get(sel),sel,null,off)
 const ct=disc.getContext('2d')
 ct.fillStyle='#f1f1f1';ct.font='28px "Times New Roman",Times,serif';ct.textAlign='center'
 ct.fillText('+z',320,24);ct.fillText('+n',618,328);ct.fillText('−n',20,328)
 $('flowTitle').textContent=rec.k+' · Section '+(slice+1)+' of '+s.length
 $('flowInfo').textContent='Centre ('+fmt(cx,1)+', '+fmt(cy,1)+', −7.5) mm. Each polygon represents one control volume.'
 $('flowRead').textContent='Point to a mesh element to read its value'
 legend('flowLegend',sel)
 const vu=extrema(get('speed'),off,D.per),T=extrema(get('t'),off,D.per)
 values('flowStats',[['Peak speed',fmt(vu[1],4)+' m/s'],['Liquid temperature',fmt(T[0]+293.15,2)+' – '+fmt(T[1]+293.15,2)+' K'],
               ['Cross-flow RMS',fmt(v[5],4)+' m/s'],['Mean wall',fmt(v[6],2)+' K']])
}
function nearest(ev){
 let [x,y]=xy(plan,ev),best=Infinity,k=0,n=0
 for(let j=0;j<3;j++){
  D.profiles[j].stations.forEach((v,i)=>{
   const d=(4*v[1]-x)**2+(4*(79-v[2])-y)**2
   if(d<best){best=d;k=j;n=i}
  })
 }
 branch=k;slice=n;showBore()
}
function flowEvents(){
 plan.onclick=nearest
 plan.onkeydown=e=>{if(['ArrowLeft','ArrowRight'].includes(e.key)){e.preventDefault();slice+=e.key==='ArrowLeft'?-1:1;showBore()}}
 for(let i=0;i<6;i++){
  let b=document.createElement('button');b.textContent=i+1;b.setAttribute('aria-label','Cut '+(i+1)+' on passage B')
  b.onclick=()=>{branch=1;slice=D.bend[i];showBore()};$('stations').appendChild(b)
 }
 list('#branch button').forEach(b=>{b.onclick=()=>{
  const q=D.profiles[branch].stations[slice][0]/D.profiles[branch].end
  branch=+b.dataset.k
  const target=q*D.profiles[branch].end,all=D.profiles[branch].stations
  slice=all.reduce((a,e,j)=>Math.abs(e[0]-target)<Math.abs(all[a][0]-target)?j:a,0)
  showBore()
 }})
 flowSelect.onchange=()=>{baseImage=null;showBore()}
 $('position').oninput=ev=>{slice=+ev.target.value;showBore()}
 $('prev').onclick=()=>{slice--;showBore()}
 $('next').onclick=()=>{slice++;showBore()}
 disc.onpointermove=ev=>{
  const [x,y]=xy(disc,ev),k=hoverDisc(x,y),key=flowSelect.value
  $('flowRead').textContent=k<0?'Point to a mesh element to read its value':
     'n '+fmt((x-320)/57,2)+' mm, z '+fmt((320-y)/57-7.5,2)+' mm  ·  '+info(get(key)[D.profiles[branch].offset+slice*D.per+k],key)
 }
}
const volume=$('volume')
let selection=null,selectionLimits=null,selectionRequest=0
let cam={yaw:-.42,pitch:.97,zoom:1},holding=null,hoverFace,queue=0
function viewTransform(x,y,z,ori){
 let [cos,sin,cp,sp]=ori
 return [cos*x+sin*y,sp*(-sin*x+cos*y)+cp*z,cp*(sin*x-cos*y)+sp*z]
}
function project(key){
 const xyz=key==='inside'?selection.points:get(key),buf=new Float32Array(xyz.length)
 const cos=Math.cos(cam.yaw),sin=Math.sin(cam.yaw),cp=Math.cos(cam.pitch),sp=Math.sin(cam.pitch)
 const ori=[cos,sin,cp,sp],cx=183,cy=0,cz=key==='inside'?57.5:key==='outer'?50:-7.5
 let a=0,b=0
 for(let i=0;i<xyz.length;i+=3){
  const x=xyz[i]-cx,y=xyz[i+1]-cy,z=xyz[i+2]-cz
  const u=x*cos+y*sin,v=(-x*sin+y*cos)*sp+z*cp
  buf[i]=u;buf[i+1]=v;buf[i+2]=(x*sin-y*cos)*cp+z*sp
  a=Math.max(a,Math.abs(u));b=Math.max(b,Math.abs(v))
 }
 const zoom=.92*cam.zoom*Math.min(volume.width/(2*a),volume.height/(2*b))
 for(let i=0;i<xyz.length;i+=3){
  buf[i]=volume.width/2+buf[i]*zoom
  buf[i+1]=volume.height/2-buf[i+1]*zoom
 }
 return {points:buf,ori}
}
const wetCache=new Map()
function wallField(){
 const field=$('surfaceField').value
 const option=$('wallCase').value
 if(!['wt','q'].includes(field)||!option||option==='ref')return field
 return (option.startsWith('d')?'d':'')+field+option.slice(-1)
}
function wetValue(k){
 if(!k.startsWith('d'))return get(k)
 if(!wetCache.has(k)){
  const origin=get(k.slice(1,-1)),variant=get(k.slice(1))
  wetCache.set(k,Float64Array.from(variant,(v,i)=>v-origin[i]))
 }
 return wetCache.get(k)
}
function wetFields(){
 if(!D.changes?.length)return
 const menu=$('wallCase'), all=D.changes
 const wallHi=Math.ceil(Math.max(...all.map(o=>o.T_max_K))*2)*.5
 const fluxHi=Math.ceil(Math.max(...all.map(o=>o.peak_q)))
 const diffHigh=Math.ceil(Math.max(...all.map(o=>o.dq_max)))
 const diffLow=Math.min(-1,Math.floor(Math.min(...all.map(o=>o.dq_min))))
 const tempHigh=Math.max(2,Math.ceil(Math.max(...all.map(o=>o.wall_max_K))*2)*.5)
 const first=D.palettes.sign
 D.palettes.heatChange=first.map((_,i)=>{
   const v=diffLow+(diffHigh-diffLow)*i/255
   const fraction=.5+.5*v/(v<0?-diffLow:diffHigh)
   return first[clamp(Math.round(fraction*255),0,255)]
 })
 for(const g of all){
  const ix=String(g.mm)
  menu.add(new Option(ix+' mm sheets',ix))
  menu.add(new Option(ix+' mm − reference','d'+ix))
  F[g.temperature]=['Wetted wall temperature','K',294,wallHi,3,'wall',293.15]
  F[g.flux]=['Heat flux into the coolant','kW/m²',-.5,fluxHi,3,'flux',0]
  F['d'+g.temperature]=['Change in wetted wall temperature','K',.4,tempHigh,3,'wall',0]
  F['d'+g.flux]=['Change in heat flux into the coolant','kW/m²',diffLow,diffHigh,3,'heatChange',0]
 }
 menu.onchange=()=>showVolume()
}
function drawVolume(){
 const k=wallField(),mesh=selection?'inside':k==='exterior'?'outer':'wall'
 $('camera').querySelector('[data-view="in"]').disabled=cam.zoom>=5.
 $('camera').querySelector('[data-view="out"]').disabled=cam.zoom<=.4
 const {points,ori}=project(mesh)
 hoverFace=selection?paint(volume,points,selection.temperature,'solid',selection.index,0,selectionLimits,selection.mode==='cutaway'?selection.region:null):paint(volume,points,wetValue(k),k)
 const ctx=volume.getContext('2d'),ox=115,oy=volume.height-105
 ctx.save()
 ctx.fillStyle='#000000c0'
 ctx.beginPath();ctx.arc(ox,oy,102,0,2*Math.PI);ctx.fill()
 ctx.font='29px "Times New Roman",Times,serif';ctx.textAlign='center'
 ;[[1,0,0],[0,1,0],[0,0,1]].forEach((q,j)=>{
   const col=['#ffab77','#83e2cf','#9abef4'][j],v=viewTransform(...q,ori)
   if(Math.hypot(v[0],v[1])<.12)return
   arrow(ctx,ox,oy,ox+65*v[0],oy-65*v[1],col,4.4)
   ctx.fillStyle=col;ctx.fillText('xyz'[j],ox+86*v[0],oy-86*v[1]+8)
 })
 ctx.restore()
 $('faceAt').textContent=surfaceHint()
}
function surfaceHint(){
 return selection?'Inspect an exposed volume for its centre temperature.':'Point to a face for its value and location'
}
function showInterior(kind){
 const cut=kind==='cutaway'
 $('removeControl').hidden=!cut
 $('thresholdControl').hidden=cut
 const h=Number($(cut?'faceLevel':'heatLevel').value)
 selection=exposedCells(D.axes,293.15,get('solid'),kind,h)
 const v=selection
 selectionLimits=cut?null:[Math.floor(h),Math.ceil(v.maximum)]
 $('lowerPlane').disabled=h<=0
 $('raisePlane').disabled=h>=N[2]-1
 if(cut){
   $('cutPosition').textContent='z = '+fmt(pos(2,h),2)+' mm'
   $('viewLabel').textContent='Cutaway temperature'
   $('cellNote').innerHTML='<strong>Cutaway.</strong> The cut exposes a horizontal layer in the front half of cells 4–9. The displayed height is the centre of its uppermost retained volume. Dark edges mark changes of face orientation and white lines separate the cells. The statistics describe the retained part of the solid. The cold plate is omitted.'
 }else{
   $('thresholdPosition').textContent=fmt(h)+' K'
   $('viewLabel').textContent='Hot volume'
   $('cellNote').innerHTML='<strong>Hot volume.</strong> Only cell volumes with centre temperatures above the selected level are visible. The colour scale follows the selected interval. The volume fraction uses the actual mesh spacing and the total volume of all twelve cells. The threshold is a display setting and has no safety significance.'
 }
 $('faces').textContent=v.count.toLocaleString('en-US')+' / '+v.temperature.length.toLocaleString('en-US')+' volumes'
 legend('surfaceLegend','solid',selectionLimits)
 values('surfaceStats',[['Volume fraction',fmt(100*v.fraction,2)+'%'],['Mean',fmt(v.mean,2)+' K'],['Maximum',fmt(v.maximum,2)+' K']])
 drawVolume()
}
function showVolume(){
 const kind=$('surfaceField').value
 const interior=kind==='cutaway'||kind==='threshold'
 $('internalControls').hidden=!interior
 const useWall=['wt','q'].includes(kind)&&D.changes?.length
 $('wallCase').hidden=!useWall
 const option=$('wallCase').value
 const modified=useWall&&option!=='ref'
 $('changeNote').hidden=!modified
 $('boundaryNote').hidden=interior||modified
 if(modified){
  const row=D.changes.find(o=>o.mm===Number(option.slice(-1)))
  const gain=option.startsWith('d')
  $('method').textContent='Fine grid   /   Six '+row.mm+' mm sheets'+(gain?' − reference':'')
  const explanation=(gain?'The field subtracts the reference on each of the 46,728 matching wetted faces. ':'The selected field uses the same coolant geometry and inlet flow as the reference. ')+
    (gain&&kind==='q'?'Blue indicates a smaller local heat flux and red a larger one. The colour transition is centred at zero. ':'')
  $('changeNote').innerHTML='<strong>Six alternating '+row.mm+' mm sheets.</strong> '+explanation+
   'The liquid gains '+fmt(row.total_W,3)+' W, an increase of '+fmt(row.extra_W,3)+' W. The area-weighted wall temperature rises by '+
   fmt(row.wall_mean_K,3)+' K. <a href="#/design">Compare the cell temperatures ↗</a>'
 }else $('method').textContent='Reference solution   /   0.128 m/s per inlet'
 $('cellNote').hidden=!interior
 if(interior){showInterior(kind);return}
 selection=null;selectionLimits=null
 const k=wallField(),arr=wetValue(k)
 if(modified&&(extrema(arr)[0]+F[k][6]<F[k][2]||extrema(arr)[1]+F[k][6]>F[k][3]))throw Error('Surface range exceeds the colour scale')
 $('viewLabel').textContent=F[k][0]
 $('faces').textContent=arr.length.toLocaleString('en-US')+' boundary faces'
 let [a,b]=extrema(arr)
 legend('surfaceLegend',k)
 values('surfaceStats',[['Minimum',info(a,k)],['Maximum',info(b,k)]])
 drawVolume()
}
function requestVolume(){
 if(queue)return
 queue=requestAnimationFrame(()=>{queue=0;drawVolume()})
}
function surfaceEvents(){
 $('faceLevel').value=D.hottest[0]
 $('heatLevel').value='373.15'
 $('surfaceField').onchange=()=>{
  cam.zoom=1
  if(['cutaway','threshold'].includes($('surfaceField').value))cam={yaw:-.39,pitch:.51,zoom:1}
  showVolume()
 }
 $('dissect').onclick=()=>{
  $('surfaceField').value='cutaway'
  $('faceLevel').value=plane===2?layer:D.hottest[0]
  cam={yaw:-.39,pitch:.51,zoom:1}
  visit('surface')
 }
 const refreshSelection=()=>{
  if(selectionRequest)return
  selectionRequest=requestAnimationFrame(()=>{selectionRequest=0;if(!$('surface').hidden)showVolume()})
 }
 $('faceLevel').oninput=$('heatLevel').oninput=refreshSelection
 $('lowerPlane').onclick=()=>{$('faceLevel').stepDown();showVolume()}
 $('raisePlane').onclick=()=>{$('faceLevel').stepUp();showVolume()}
 $('thermalReset').onclick=()=>{$('heatLevel').value='373.15';showVolume()}
 list('#camera button').forEach(b=>b.onclick=()=>{
  const opt=b.dataset.view
  if(opt==='in'||opt==='out'){
   cam.zoom=clamp(cam.zoom*(opt==='in'?1.2:1/1.2),.4,5)
   drawVolume()
   return
  }
  cam={yaw:opt==='iso'?-.42:0,pitch:opt==='top'?Math.PI/2:opt==='front'?0:.97,zoom:1}
  drawVolume()
 })
 volume.onpointerdown=e=>{
  if(holding)return
  if(e.pointerType!=='mouse')volume.onpointermove(e)
  holding=[e.clientX,e.clientY,cam.yaw,cam.pitch,e.pointerId]
  volume.setPointerCapture(e.pointerId)
 }
 volume.onpointermove=e=>{
  if(holding){
   if(Math.hypot(e.clientX-holding[0],e.clientY-holding[1])<2)return
   cam.yaw=holding[2]-(e.clientX-holding[0])*.007
   cam.pitch=clamp(holding[3]+(e.clientY-holding[1])*.007,-Math.PI/2,Math.PI/2)
   requestVolume()
   return
  }
  let j=hoverFace(...xy(volume,e)),field=wallField()
  if(j<0){$('faceAt').textContent=surfaceHint();return}
  if(selection){
   const id=selection.index[j]
   const i=id%N[0],m=Math.floor(id/N[0])%N[1],l=Math.floor(id/(N[0]*N[1]))
   const coordinates=[i,m,l].map((a,b)=>fmt(pos(b,a),2)).join(', ')
   $('faceAt').textContent='Cell '+(1+Math.floor(i/6))+'  ·  '+info(selection.temperature[id],'solid')+'  ·  ('+coordinates+') mm'
   return
  }
  const xyz=get(field==='exterior'?'outer':'wall'),off=j*12
  const tri=xyz[off+6]===xyz[off+9]&&xyz[off+7]===xyz[off+10]&&xyz[off+8]===xyz[off+11],n=tri?3:4
  let p=[0,0,0]
  for(let i=0;i<3;i++)for(let it=0;it<n;it++)p[i]+=xyz[off+it*3+i]/n
  $('faceAt').textContent=info(wetValue(field)[j],field)+'  ·  ('+p.map(q=>fmt(q,2)).join(', ')+') mm'
 }
 volume.onpointerup=volume.onlostpointercapture=volume.onpointercancel=e=>{if(holding&&holding[4]===e.pointerId)holding=null}
 volume.onwheel=e=>{e.preventDefault();cam.zoom=clamp(cam.zoom*Math.exp(-e.deltaY*.0015),.4,5);requestVolume()}
 volume.onkeydown=e=>{
  const key=e.key
  if(!['ArrowUp','ArrowDown','ArrowLeft','ArrowRight','+','=','-'].includes(key))return
  e.preventDefault()
  if(key==='ArrowRight')cam.yaw+=.1
  if(key==='ArrowLeft')cam.yaw-=.1
  if(key==='ArrowUp')cam.pitch+=.1
  if(key==='ArrowDown')cam.pitch-=.1
  if(key==='+'||key==='=')cam.zoom*=1.15
  if(key==='-')cam.zoom/=1.15
  cam.pitch=clamp(cam.pitch,-Math.PI/2,Math.PI/2);cam.zoom=clamp(cam.zoom,.4,5)
  requestVolume()
 }
}
const solid=$('solid'),N=D.axes.map(a=>a.length-1),names=['x','y','z']
let plane=2,layer=D.hottest[0],querySolid
const pos=(a,i)=>(D.axes[a][i]+D.axes[a][i+1])/2
function showCells(){
 let axes=plane===0?[1,2]:plane===1?[0,2]:[0,1]
 const [a,b]=axes,u=D.axes[a],v=D.axes[b],nu=N[a],nv=N[b]
 const width=u[nu]-u[0],height=v[nv]-v[0]
 layer=clamp(layer,0,N[plane]-1)
 $('layer').max=N[plane]-1;$('layer').value=layer
 $('lprev').disabled=layer===0;$('lnext').disabled=layer===N[plane]-1
 $('layerNum').textContent='Layer '+(layer+1)+' / '+N[plane]
 $('layerTitle').textContent=names[plane]+' = '+fmt(pos(plane,layer),2)+' mm'
 $('layerExtent').textContent=names[a]+' from '+fmt(u[0],0)+' to '+fmt(u[nu],0)+' mm    ·    '+names[b]+' from '+fmt(v[0],0)+' to '+fmt(v[nv],0)+' mm'
 $('layerHint').textContent='Rightwards +'+names[a]+'    ·    Upwards +'+names[b]
 const point=new Int32Array(nu*nv),nodes=new Float32Array(nu*nv*12),T=get('solid')
 solid.width=plane===0?1100:1680;solid.height=Math.round(solid.width*height/width)
 const scaleX=solid.width/width,scaleY=solid.height/height
 const loc=[]
 let max=-Infinity,min=Infinity,sum=0
 for(let j=0;j<nv;j++){
  for(let i=0;i<nu;i++){
   let q=[0,0,0];q[a]=i;q[b]=j;q[plane]=layer
   const ix=q[0]+N[0]*(q[1]+N[1]*q[2]),id=i+nu*j
   point[id]=ix;loc.push(q)
   const x0=(u[i]-u[0])*scaleX,x1=(u[i+1]-u[0])*scaleX
   const y0=(v[nv]-v[j])*scaleY,y1=(v[nv]-v[j+1])*scaleY
   nodes.set([x0,y0,0,x1,y0,0,x1,y1,0,x0,y1,0],id*12)
   const t=T[ix]+293.15
   max=Math.max(t,max);min=Math.min(t,min)
   sum+=t*(u[i+1]-u[i])*(v[j+1]-v[j])
  }
 }
 const limits=$('localScale').checked?[Math.floor(min*10)/10,Math.ceil(max*10)/10]:null
 querySolid=paint(solid,nodes,T,'solid',point,0,limits)
 legend('layerLegend','solid',limits)
 values('layerStats',[['Minimum',fmt(min)+' K'],['Area mean',fmt(sum/(height*width))+' K'],['Maximum',fmt(max)+' K'],['Range',fmt(max-min)+' K']])
 if(a===0){
  const ct=solid.getContext('2d')
  ct.lineWidth=1.5;ct.strokeStyle='#ffffffb5'
  for(let i=1;i<12;i++){const x=solid.width*i/12;ct.beginPath();ct.moveTo(x,0);ct.lineTo(x,solid.height);ct.stroke()}
 }
 $('solidAt').textContent='Point to a control volume for its temperature'
 solid.onpointermove=e=>{
   const j=querySolid(...xy(solid,e))
   if(j<0)return
   const q=loc[j]
   $('solidAt').textContent='Cell '+(1+Math.floor(q[0]/6))+'  ·  '+info(T[point[j]],'solid')+'  ·  ('+q.map((n,i)=>fmt(pos(i,n))).join(', ')+') mm'
 }
}
function cellEvents(){
 $('orientation').onchange=e=>{plane=+e.target.value;layer=D.hottest[2-plane];showCells()}
 $('layer').oninput=e=>{layer=+e.target.value;showCells()}
 $('lprev').onclick=()=>{layer--;showCells()}
 $('lnext').onclick=()=>{layer++;showCells()}
 $('localScale').onchange=showCells
 $('hotspot').onclick=()=>{plane=2;layer=D.hottest[0];$('orientation').value=2;showCells()}
}
let frame=0
function option(x,text){let opt=document.createElement('option');opt.textContent=text;opt.value=x;return opt}
let photoRequest=0
async function showOriginal(){
 const token=++photoRequest
 const gallery=D.gallery,n=gallery.length
 frame=(frame+n)%n
 const item=gallery[frame]
 $('group').value=item.group
 $('frame').replaceChildren()
 gallery.forEach((u,i)=>{if(u.group===item.group)$('frame').appendChild(option(i,u.title))})
 $('frame').value=frame
 const key='pic_'+item.key
 if(!local&&!files[key]){
  $('expand').disabled=true
  $('raw').removeAttribute('href')
  $('nativeTitle').textContent='Loading image…'
  $('nativeFull').hidden=true
  await need(key)
  if(token!==photoRequest)return
  $('expand').disabled=false
  $('nativeFull').hidden=false
 }
 if(token!==photoRequest)return
 $('expand').disabled=false
 $('nativeFull').hidden=false
 const uri=local?'data:image/png;base64,'+$('arr_'+key).textContent:files[key]
 $('nativeFull').src=uri;$('nativeFull').alt=item.title
 $('raw').href=uri;$('raw').download=item.key+'.png'
 $('nativeTitle').textContent=item.title
 $('nativeRange').textContent=(item.limits?item.limits+'   ·   ':'')+item.pixels+' pixels'
 $('frameNum').textContent=(frame+1)+' / '+n
 $('object').textContent=item.name
 $('orientationName').textContent='View   ·   '+item.view
 $('openFrame').href='#/original/'+item.key
 $('caseName').textContent=item.configuration+'   ·   '+(item.study==='sst_fine'?'Reference geometry and conditions':'Additional study')
 const similar=[]
 const labels={fine:'Reference',detail:'Detail',lam:'Laminar',layout_bank:'Clustered',layout_near:'Offset',layout_even:'Alternating',even:'1 mm fine',thick:'4 mm fine',eight:'Eight sheets',tailored1:'Peak · 6 mm',balanced1:'Range · 6 mm',joint1:'Joint · 6 mm',tailored4:'Peak · 24 mm',balanced4:'Range · 24 mm',joint4:'Joint · 24 mm'}
 for(let i=0;i<gallery.length;i++){
  const target=gallery[i]
  if((target.frame!==item.frame)&&(target.frame!=='body-broad'||item.frame!=='assembly')&&(target.frame!=='cell-broad'||item.frame!=='cell-vertical')&&(target.frame!=='assembly'||item.frame!=='body-broad')&&(target.frame!=='cell-vertical'||item.frame!=='cell-broad'))continue
  const b=document.createElement('button')
  b.textContent=(labels[target.series]||target.group)+(['body-broad','cell-broad'].includes(target.frame)?' · wide':'')
  b.title=target.configuration
  b.setAttribute('aria-pressed',i===frame)
  b.onclick=()=>{frame=i;showOriginal()}
  similar.push(b)
 }
 $('relatedFrames').replaceChildren(...similar)
 $('relatedFrames').hidden=similar.length<2
 $('caseHint').textContent=item.saved?'Open the matching case and data, display the named graphics object and restore its saved camera.':'This view was exported in a separate graphics session. The supplementary material retains the original frame.'
 if(location.hash.startsWith('#/original/')&&location.hash!=='#/original/'+item.key){
   try{history.replaceState(null,'','#/original/'+item.key)}catch{}
 }
 if($('lightbox').open)displayPhoto()
}
function galleryEvents(){
 const groups=[...new Set(D.gallery.map(e=>e.group))]
 for(const g of groups)$('group').appendChild(option(g,g))
 $('frame').onchange=e=>{frame=+e.target.value;showOriginal()}
 $('group').onchange=e=>{frame=D.gallery.findIndex(q=>q.group===e.target.value);showOriginal()}
 $('imgPrev').onclick=()=>{frame--;showOriginal()}
 $('imgNext').onclick=()=>{frame++;showOriginal()}
}
function displayPhoto(){
 $('photoTitle').textContent=$('frameNum').textContent+'   ·   '+$('nativeTitle').textContent
 const img=$('zoomed')
 img.src=$('nativeFull').src
 img.alt=$('nativeFull').alt
 $('photoScroll').classList.remove('full')
 $('fit').textContent='Actual size'
}
function lightboxEvents(){
 const modal=$('lightbox')
 $('expand').onclick=()=>{
  displayPhoto()
  modal.showModal()
  $('dismiss').focus({preventScroll:true})
 }
 $('dismiss').onclick=()=>modal.close()
 $('fit').onclick=$('zoomed').onclick=()=>{
  const full=$('photoScroll').classList.toggle('full')
  $('fit').textContent=full?'Fit image':'Actual size'
 }
 $('photoPrev').onclick=()=>{frame--;showOriginal()}
 $('photoNext').onclick=()=>{frame++;showOriginal()}
 window.addEventListener('keydown',e=>{
  if($('original').hidden||e.ctrlKey||e.altKey||e.metaKey)return
  if(!modal.open&&['SELECT','INPUT'].includes(e.target.tagName))return
  if(e.key==='ArrowRight'||e.key==='ArrowLeft'){
   e.preventDefault()
   frame+=e.key==='ArrowRight'?1:-1
   showOriginal()
  }
 })
}
let navigation=0
async function go(id){
 const token=++navigation
 if(!pages.includes(id))id='overview'
 $('problem').hidden=true
 $('busy').hidden=true
 for(const page of list('main section'))page.hidden=true
 for(const b of list('nav button'))b.setAttribute('aria-pressed',b.dataset.page===((id==='contact'||id==='sampling')?'cells':(id==='reverse'||id==='conditions'||id==='outlets')?'flow':id==='plate'?'surface':(id==='gauges'||id==='performance')?'design':id))
 if($('lightbox').open)$('lightbox').close()
 window.scrollTo(0,0)
 const required={
  overview:[],guide:[],assembly:[],sampling:['outer','exterior'],flow:['plan','planIDs','disc','speed','t','p'],
  surface:['outer','wall','exterior','wt','q','shear','yp','solid',...(D.changes||[]).flatMap(r=>[r.temperature,r.flux])],cells:['solid'],
  original:['pic_'+D.gallery[frame].key],design:D.comparison?['stacks']:[],performance:['stacks'],contact:['solid'],conditions:['operating'],outlets:['exitFields'],reverse:['disc','normal'],plate:['prisms','metal','t'],gauges:(D.gauges||[]).map(batch=>batch.field)
 }[id]
 try{
  if(!local&&required.some(k=>!arrays[k]&&!files[k])){
   $('busy').hidden=false
   await Promise.all(required.map(need))
  }
  if(token!==navigation)return
  $('busy').hidden=true
  const renders={flow:showBore,surface:showVolume,cells:showCells,original:showOriginal}
  if(renders[id])await renders[id]()
  if(id==='guide')guidePage()
  if(id==='assembly')assemblyApp.show()
  if(id==='sampling')sampleApp.show()
  if(id==='contact')setupContact()
  if(id==='conditions')showOperating()
  if(id==='outlets')showOutletMaps()
  if(id==='reverse')setupReverse()
  if(id==='plate')setupPlate()
  if(id==='gauges')showGauges()
  if(id==='design'&&typeof showDesign==='function')showDesign()
  if(id==='performance')showPerformance()
  if(token!==navigation)return
  $(id).hidden=false
  if(id==='original'||id==='design')$('method').textContent=id==='original'?'Original Fluent exports':'Separate design study'
  document.title='Channel 03 • '+(id==='overview'?'Thermal field atlas':$(id).querySelector('h2').textContent)
  if(id==='overview')$('method').textContent='Steady flow   /   '+D.cells.toLocaleString('en-US')+' control volumes'
  if(!['overview','original','design','surface'].includes(id))$('method').innerHTML='Reference solution &nbsp; / &nbsp; 0.128 <span class="si">m/s</span> per inlet'
  if(id==='sampling')$('method').textContent='Area means   /   Original cell surfaces'
  if(id==='assembly')$('method').textContent='Model geometry   /   Dimensions in mm'
  if(id==='guide')$('method').textContent='Guide to the accompanying results'
  if(id==='performance')$('method').textContent='Conjugate solutions   /   Perfect thermal contacts'
  if(id==='gauges')$('method').textContent='Prescribed plate trace   /   Fixed mass'
  if(id==='plate')$('method').textContent='Metal and coolant   /   886,716 control volumes'
  if(id==='outlets')$('method').textContent='Outlet faces   /   Conservative area averages'
  if(id==='conditions')$('method').textContent='Boundary conditions   /   Coarse conjugate solutions'
  if(id==='reverse')$('method').textContent='Signed face fluxes   /   1,295 internal sections'
  if(id==='contact')$('method').textContent='Prescribed base   /   Cell conduction only'
  document.body.dataset.page=id
  document.body.dataset.ready='yes'
 }catch(error){if(token===navigation)reportError(error)}
}
function visit(id){
 const fragment='#/'+id
 if(location.hash===fragment)go(id)
 else location.hash=fragment
}
function route(){
 const id=location.hash.slice(2)
 if(id.startsWith('original/')){
   const found=D.gallery.findIndex(it=>it.key===id.slice('original/'.length))
   frame=Math.max(0,found)
   go('original')
 }else if(id==='cutaway'||id==='hot'){
   $('surfaceField').value=id==='hot'?'threshold':'cutaway'
   cam={yaw:-.39,pitch:.51,zoom:1}
   go('surface')
 }else go(id)
}
function start(){
 const entries=[['Peak cell temperature',fmt(M.t_peak),'K'],['Mixed outlet',fmt(M.Tmix,4),'K'],
                ['Static pressure drop',fmt(M.pdrop),'Pa'],['Heat to coolant',fmt(M.qfluid,3),'W']]
 $('metrics').innerHTML=entries.map(e=>'<div class="metric"><span>'+e[0]+'</span><b>'+e[1]+' <i>'+e[2]+'</i></b></div>').join('')
 wetFields();flowEvents();surfaceEvents();cellEvents();galleryEvents();lightboxEvents()
 $('explore').onclick=()=>visit('flow')
 for(const b of list('nav button'))b.onclick=()=>visit(b.dataset.page)
 list('select').forEach(s=>s.selectedIndex=0)
 $('localScale').checked=false
 window.addEventListener('hashchange',route)
 route()
}
function reportError(error){
 $('busy').hidden=true
 $('problem').hidden=false
 $('problem').textContent='The requested view could not be loaded. '+error
 document.body.dataset.ready='error'
}
window.addEventListener('error',e=>reportError(e.message))
window.addEventListener('unhandledrejection',e=>reportError(e.reason))
try{start()}catch(e){reportError(e.message)}