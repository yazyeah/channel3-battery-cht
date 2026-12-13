const assemblyApp=(()=>{
 const spec=assemblyGeometry
 let model,items=[],stack,ready=false,ticket=0
 const state={yaw:-23,pitch:20,mode:'open',mobile:false}
 const cv=$('asmView'),lift=$('asmLift'),select=$('asmBuild')
 function redraw(quick=false){
  cancelAnimationFrame(ticket)
  ticket=requestAnimationFrame(()=>{
   if($('assembly').hidden)return
   const m=state.mode,raised=['plate','open'].includes(m),gap=raised?+lift.value:0
   const objects=[]
   if(m!=='cells'){
    objects.push([raised?model.open:model.plate,0])
    for(const p of model.fluid)objects.push([p,gap])
   }
   if(m!=='plate')for(const p of stack.parts)objects.push([p,2*gap])
   state.mobile=window.innerWidth<580
   paintAssembly(cv,objects,state,quick)
   cv.dataset.camera=[state.yaw,state.pitch].join(',')
   cv.dataset.mode=m;cv.dataset.lift=String(gap)
   cv.dataset.design=select.value
   cv.dataset.preview=String(quick)
  })
 }
 function choose(id){
  const record=items[+id]
  stack=model.solids(record)
  const cellWidth=336+record.widths.reduce((a,b)=>a+b,0)
  const table=$('asmDimensions')
  table.replaceChildren()
  const rows=[['Stack length',fmt(cellWidth,0)+' mm'],['End margin',fmt(stack.margin,1)+' mm'],
   ['Added mass',fmt(record.mass,4)+' kg'],['Sheets',String(record.widths.length)]]
  for(const [k,value] of rows){
   const line=document.createElement('div'),reading=document.createElement('b')
   line.className='asmItem';reading.textContent=value;line.append(k,reading);table.append(line)
  }
  const detail=document.createElement('p')
  detail.textContent=record.gaps.length?'Gaps '+record.gaps.join(', ')+'. Thicknesses in the same order are '+record.widths.map(x=>String(+x.toFixed(2))).join(', ')+' mm.':'The twelve cells are in direct contact. Both end margins measure 15 mm.'
  if(record.widths.length&&new Set(record.widths).size===1)detail.textContent='Gaps '+record.gaps.join(', ')+'. Each aluminium sheet is '+record.widths[0]+' mm thick.'
  table.append(detail)
  redraw()
 }
 function explain(quick=false){
  const m=state.mode,gap=+lift.value
  $('asmMotion').hidden=['full','cells'].includes(m)
  $('asmHeight').textContent=gap+' mm'
  $('asmCut').textContent={
   open:'The top half of the plate is hidden. The liquid is raised by '+gap+' mm and the stack by '+2*gap+' mm for visibility.',
   plate:'Section at mid-depth. The liquid volumes are raised by '+gap+' mm. The upper half of the plate and the cell stack are hidden.',
   full:'All components are seated. The coolant volumes terminate flush with the two long edges of the plate.',
   cells:'The plate and the liquid are hidden. Each gold strip represents one solid aluminium sheet.'
  }[m]
  if(!gap&&m==='plate')$('asmCut').textContent='The upper half of the plate and the cells are hidden. The coolant occupies all three machined passages.'
  if(m==='cells'&&!items[+select.value].gaps.length)$('asmCut').textContent='The plate and liquid are hidden. Choose a configuration with sheets to see the gaps in gold.'
  redraw(quick)
 }
 function camera(yaw,pitch,quick=false){
  state.yaw=((yaw+540)%360)-180;state.pitch=clamp(pitch,-90,90)
  redraw(quick)
 }
 function show(){
  if(!ready){
   model=makeAssembly(spec)
   const seen=new Set()
   for(const c of solvedCases){
    const id=JSON.stringify([c.gaps,c.widths])
    if(seen.has(id))continue
    const single=new Set(c.widths).size===1
    const label=c.label+(single?' · '+c.widths[0]+' mm':'')
    select.append(option(items.length,label))
    items.push(c);seen.add(id)
   }
   const names=['inner','middle','outer']
   for(const [i,path] of spec.runs.entries()){
    const row=document.createElement('tr')
    for(const text of [path.name+' '+names[i],path.path[0][0],fmt(path.length,3)]){
     const col=document.createElement('td');col.textContent=text;row.append(col)
    }
    const marker=document.createElement('i')
    marker.className='dot';marker.style.backgroundColor='rgb('+model.materials[path.name].join(',')+')'
    row.firstChild.prepend(marker)
    $('asmPaths').append(row)
   }
   select.onchange=()=>{
    if(state.mode==='plate')list('[data-asm="open"]')[0].click()
    choose(select.value);explain()
   }
   for(const b of list('[data-asm]'))b.onclick=()=>{
    for(const other of list('[data-asm]'))other.setAttribute('aria-pressed',other===b)
    state.mode=b.dataset.asm
    explain()
   }
   $('asmIso').onclick=()=>camera(-23,20)
   $('asmTop').onclick=()=>camera(0,90)
   $('asmSide').onclick=()=>camera(0,0)
   lift.oninput=()=>explain(true);lift.onchange=()=>explain()
   let origin
   cv.onpointerdown=e=>{
    if(!e.isPrimary||e.button!==0)return
    origin=[e.clientX,e.clientY,state.yaw,state.pitch]
    cv.setPointerCapture(e.pointerId)
   }
   cv.onpointermove=e=>{
    if(origin&&cv.hasPointerCapture(e.pointerId))camera(origin[2]-(e.clientX-origin[0])*.46,origin[3]+(e.clientY-origin[1])*.36,true)
   }
   cv.onlostpointercapture=()=>{origin=null;redraw()}
   cv.onkeydown=e=>{
    const d={ArrowLeft:[-10,0],ArrowRight:[10,0],ArrowUp:[0,8],ArrowDown:[0,-8]}[e.key]
    if(e.key==='Home'){e.preventDefault();camera(-23,20)}
    if(d){e.preventDefault();camera(state.yaw+d[0],state.pitch+d[1])}
   }
   window.addEventListener('resize',()=>{if(!$('assembly').hidden)redraw()})
   choose(0);ready=true
  }
  explain()
 }
 return {show}
})()
