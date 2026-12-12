let metalGrid=null,metalTemperature=null,metalMode='both',metalAxis=0,metalSpan=0
let metalLevels=[183,-19,-7.5],metalFrames=[],metalFrameRequest=0
const metalNames=['X','Y','Z']
function plateRuler(ctx,x0,y0,x1,y1,scale){
 ctx.save()
 ctx.lineCap='butt'
 ctx.beginPath();ctx.moveTo(x0,y0);ctx.lineTo(x1,y1)
 ctx.lineWidth=4.5*scale;ctx.strokeStyle='rgba(5,11,19,.7)';ctx.stroke()
 ctx.setLineDash([14*scale,10*scale]);ctx.strokeStyle='#fff';ctx.lineWidth=2.5*scale;ctx.stroke();ctx.restore()
}
function platePosition(axis,x){
 const s=$('metal'+metalNames[axis])
 return clamp(Math.round(20*x)/20,+s.min,+s.max)
}
function metalMaterial(cell){
 if(cell>=D.liquid)return 'Aluminium'
 return 'Coolant '+D.profiles[+(cell>=D.profiles[1].offset)+ +(cell>=D.profiles[2].offset)].k
}
function paintMetal(cut,canvas,level,minU,spanU,vtop,spanV,reading,lohi){
 const sx=canvas.width/spanU,sy=canvas.height/spanV
 const coord=through(cut.points,(u,v)=>[(u-minU)*sx,(vtop-v)*sy])
 if(metalMode==='solid')for(let i=0;i<cut.ids.length;i++){
  if(cut.ids[i]<D.liquid)coord.fill(-1,12*i,12*i+12)
 }
 const hit=paint(canvas,coord,metalTemperature,'metal',cut.ids,0,lohi)
 const ctx=canvas.getContext('2d')
 if(cut.axis===2&&metalAxis===0){
  const at=(level-minU)*sx
  plateRuler(ctx,at,0,at,canvas.height,1.2)
 }else{
  const at=(vtop-level)*sy
  plateRuler(ctx,0,at,canvas.width,at,1.2)
 }
 const label=metalNames[cut.axis].toLowerCase()
 const probe=event=>{
  const [x,y]=xy(canvas,event),i=hit(x,y)
  const inside=x>=0&&x<canvas.width&&y>=0&&y<canvas.height
  const u=platePosition(cut.axis===0?1:0,minU+x/sx)
  const v=platePosition(cut.axis===2?1:2,vtop-y/sy)
  const text=i>=0?metalMaterial(cut.ids[i])+'  ·  '+info(metalTemperature[cut.ids[i]],'metal'):
     (inside&&metalMode==='solid'?'Coolant passage':'Select a mesh element')
  $(reading).textContent=text
  return inside?[u,v]:null
 }
 $(reading).textContent='Point to the section for a local reading'
 canvas.onpointermove=probe
 canvas.onclick=event=>{
  const point=probe(event)
  if(!point)return
  if(cut.axis===2){metalLevels[0]=point[0];metalLevels[1]=point[1]}
  else metalLevels[2]=point[1]
  renderPlate()
  probe(event)
 }
}
function displayCut(axis){
 const z=metalLevels[axis]
 if(!metalFrames[axis]||Math.abs(metalFrames[axis].value-z)>1.e-9)
   metalFrames[axis]=plateCut(metalGrid,axis,z,metalTemperature)
 return metalFrames[axis]
}
function renderPlate(){
 const level=metalLevels[metalAxis],along=1-metalAxis
 const label=metalNames[metalAxis].toLowerCase(),panning=metalNames[along].toLowerCase()
 const bounds=metalMode==='solid'?[294.25,296.20]:[293.1,296.3]
 const view=displayCut(2),vertical=displayCut(metalAxis)
 const board=$('plateVertical'),width=metalAxis===0?158:366,base=metalAxis===0?-79:0
 const size=metalSpan||width
 const pan=$('zoomCentre')
 pan.min=base+size/2;pan.max=base+width-size/2
 const focus=clamp(metalLevels[along],+pan.min,+pan.max)
 pan.value=focus
 const left=focus-size/2
 $('zoomNow').textContent=panning+'  '+fmt(left,2)+' to '+fmt(left+size,2)+' mm'
 for(let k=0;k<3;k++){
  const elem='metal'+metalNames[k]
  $(elem).value=metalLevels[k]
  $(elem+'Now').textContent=fmt(metalLevels[k],2)+' mm'
 }
 $('metalLevelX').hidden=metalAxis!==0
 $('metalLevelY').hidden=metalAxis!==1
 $('plateZoomBox').hidden=!metalSpan
 document.querySelector('#metalZoom button').textContent=metalAxis===0?'Full width':'Full length'
 list('#verticalType button').forEach(b=>b.setAttribute('aria-pressed',+b.dataset.axis===metalAxis))
 list('#metalZoom button').forEach(b=>b.setAttribute('aria-pressed',+b.dataset.span===metalSpan))
 $('verticalHeading').textContent='Vertical section at '+label+' = '+fmt(level,2)+' mm'
 $('verticalBand').textContent='Span '+fmt(size,0)+' mm  ·  +'+panning+' to the right, +z up'
 $('planBand').textContent='z = '+fmt(metalLevels[2],2)+' mm'
 board.width=metalSpan?size*28:width*(width===158?14:7)
 board.height=metalSpan?420:15*(width===158?14:7)
 paintMetal(view,$('platePlan'),level,0,366,79,158,'planReading',bounds)
 paintMetal(vertical,board,metalLevels[2],left,size,0,15,'verticalReading',bounds)
 legend('metalLegend','metal',bounds)
 const [l,m]=vertical.stats
 const t=v=>fmt(v,3)+' K'
 const stats=[['Mean metal',t(m.mean)],['Metal peak',t(m.max)]]
 if(metalMode==='both')stats.push(['Mean coolant',l.area?t(l.mean):'No liquid'],['Coolant area',fmt(l.area,2)+' mm²'])
 else stats.push(['Metal minimum',t(m.min)],['Metal area',fmt(m.area,2)+' mm²'])
 stats.push(['Height of plate','15.00 mm'])
 values('plateStats',stats)
}
function requestPlate(){
 if(!metalFrameRequest)metalFrameRequest=requestAnimationFrame(()=>{
  metalFrameRequest=0;renderPlate()
 })
}
function setupPlate(){
 if(!metalGrid){
  metalGrid=plateMesh(D,get('prisms'))
  metalTemperature=new Float64Array(metalGrid.total)
  metalTemperature.set(get('t'))
  metalTemperature.set(get('metal'),D.liquid)
 }
 list('#verticalType button').forEach(b=>b.onclick=()=>{metalAxis=+b.dataset.axis;renderPlate()})
 list('#metalZoom button').forEach(b=>b.onclick=()=>{metalSpan=+b.dataset.span;renderPlate()})
 $('metalMode').onchange=e=>{metalMode=e.target.value;renderPlate()}
 $('zoomCentre').oninput=e=>{metalLevels[1-metalAxis]=+e.target.value;requestPlate()}
 metalNames.forEach((s,j)=>$('metal'+s).oninput=e=>{metalLevels[j]=+e.target.value;requestPlate()})
 function preset(j){
  const [axis,x,y,z]=[[1,40,78.8,-7.5],[0,183,-19,-7.5],[0,298,0,-7.5],[0,183,-19,-1]][j]
  metalAxis=axis;metalLevels=[x,y,z];metalSpan=0
  renderPlate()
 }
 list('#metalPresets button').forEach(b=>b.onclick=()=>preset(+b.dataset.preset))
 $('metalReset').onclick=()=>{metalMode='both';$('metalMode').value='both';preset(1)}
 renderPlate()
}
