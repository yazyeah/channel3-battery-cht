
// Compare only fully solved configurations on one mesh level. Read individual
// cell maxima from the volume field and cross-check every volume mean.
let performanceView
function showPerformance(){
 if(!performanceView)performanceView=buildPerformance()
 performanceView.redraw()
}
function buildPerformance(){
 const grid=$('perfGrid'),mass=$('perfMass'),sort=$('perfOrder'),rows=$('perfRows')
 const cases=new Map(),T=get('stacks')
 let mode=0,cell=0,chosen=null,ref=null,visible=[],bound=1
 const average=x=>x.reduce((a,v)=>a+v,0)/x.length
 for(const r of solvedCases){
  const nx=r.owner.length,nz=r.z.length-1
  const vol=Array(12).fill(0),num=Array(12).fill(0),peak=Array(12).fill(-Infinity)
  for(let j=0;j<r.layers;j++)for(let i=0;i<nx;i++){
   const id=r.owner[i]-1
   if(id<0)continue
   for(let l=0;l<nz;l++){
    const q=T[r.offset+(j*nx+i)*nz+l]
    const v=(r.edges[i+1]-r.edges[i])*(r.z[l+1]-r.z[l])*148/r.layers
    num[id]+=q*v;vol[id]+=v
    if(q>peak[id])peak[id]=q
   }
  }
  const means=num.map((v,i)=>v/vol[i])
  if(vol.some(v=>Math.abs(v-28*148*115)>1e-5)||Math.abs(Math.max(...peak)-r.peak)>1e-7||
      Math.abs(Math.max(...means)-Math.min(...means)-r.spread)>1e-7||
      means.some((v,i)=>Math.abs(v-r.means[i])>1e-7))throw Error('Coupled cell statistics differ from the volume field')
  const sets=[means,peak],delta=sets.map(q=>q.map(v=>v-average(q)))
  const total=r.widths.reduce((s,w)=>s+w,0)
  if(Math.abs(r.mass-total*148*115*2698e-9)>1e-9)throw Error('Inconsistent added mass')
  cases.set(r,{sets,delta,total:Math.round(total*1e5)/1e5})
 }
 const all=()=>solvedCases.filter(r=>r.level===grid.value)
 for(const name of ['fine','medium','coarse']){
  if(solvedCases.some(s=>s.level===name&&s.gaps.length))grid.appendChild(option(name,name[0].toUpperCase()+name.slice(1)))
 }
 for(let i=1;i<=12;i++){
  const number=document.createElement('span')
  number.textContent=i
  $('perfIDs').appendChild(number)
 }
 const buttons=list('#perfKind button')
 const signed=(v,d=3)=>(+v.toFixed(d)>0?'+':'')+fmt(v,d)
 const levels=['coarse','medium','fine']
 const matchKey=(r,level)=>JSON.stringify([level,r.gaps,r.widths])
 const crossGrid=new Map(solvedCases.map(r=>[matchKey(r,r.level),r]))
 if(crossGrid.size!==solvedCases.length)throw Error('Ambiguous coupled comparison')
 function readout(){
  const A=ref,B=chosen
  $('perfCompare').textContent=caseName(B)+'  −  '+caseName(A)
  $('perfGain').textContent='Peak '+signed(B.peak-A.peak)+' K   ·   Range '+signed(B.spread-A.spread)+' K   ·   Mass '+signed(B.mass-A.mass,4)+' kg'
  const t=$('perfAcross')
  levels.forEach((level,j)=>{
   const a=crossGrid.get(matchKey(A,level)),b=crossGrid.get(matchKey(B,level))
   for(const row of t.rows)row.cells[j+1].classList.toggle('activeLevel',level===grid.value)
   for(const [i,key] of ['peak','spread'].entries()){
    t.rows[i+1].cells[j+1].textContent=(a&&b)?signed(b[key]-a[key],4):'—'
   }
  })
 }
 function select(r,j){
  if(!visible.includes(r)||j<0||j>=12)return
  const changeLayout=chosen!==r
  chosen=r;cell=j
  const m=cases.get(r)
  for(const [i,row] of [...rows.children].entries()){
   row.classList.toggle('picked',visible[i]===r)
   for(const [index,item] of [...row.lastElementChild.children].entries()){
    const active=visible[i]===r&&index===j
    item.setAttribute('aria-pressed',active)
    item.tabIndex=active?0:-1
   }
  }
  $('perfName').textContent=caseName(r)+'   /   Cell '+(j+1)
  $('perfValue').textContent=(mode?'Maximum ':'Mean ')+fmt(m.sets[mode][j],4)+' K    ·    Row average '+fmt(average(m.sets[mode]),4)+' K    ·    '+signed(m.delta[mode][j],4)+' K'
  const link=$('perfRaw')
  const raw=['cell-peak','cell-hot','cell-vertical'].map(k=>D.gallery.find(q=>q.study===r.study&&q.frame===k)).find(Boolean)
  link.hidden=!raw
  if(raw){
   link.href='#/original/'+raw.key
   link.title=raw.configuration+'  /  '+raw.title
  }else{
   link.removeAttribute('href')
   link.removeAttribute('title')
  }
  $('perfGeometry').textContent=r.gaps.length
      ?'Gaps '+r.gaps.join(', ')+'   /   Thickness (mm) '+r.widths.map(x=>fmt(x,2)).join(', ')
      :'Original module without intercell sheets'
  if(changeLayout||!ref||ref===chosen){
   const pool=all().filter(x=>x!==r)
   const equal=pool.find(x=>cases.get(x).total===m.total&&x.study.endsWith(m.total===6?'_even':'_thick4'))
   ref=equal||pool[0]
   $('perfA').replaceChildren(...pool.map(x=>option(x.study,'Against '+caseName(x))))
   $('perfA').value=ref.study
  }
  readout()
 }
 function redraw(){
  const limit=mass.value
  visible=all().filter(s=>limit==='all'||cases.get(s).total===Number(limit))
                       .sort((a,b)=>a[sort.value]-b[sort.value]||a.peak-b.peak)
  if(!visible.length)throw Error('Empty design set')
  const title=mode?'Cell maxima':'Volume means'
  $('perfCaption').textContent=title+'   /   Deviation from each row average'
  $('perfScope').textContent=visible.length+' of '+all().length+' layouts   ·   0.128 m/s at each inlet   ·   137.249 W generated'
  buttons.forEach((b,i)=>b.setAttribute('aria-pressed',i===mode))
  const scale=Math.max(...visible.flatMap(r=>cases.get(r).delta[mode].map(Math.abs)))
  bound=Math.max(.05,Math.ceil(20*scale)/20)
  legend('perfLegend','normal',[-bound,bound])
  $('perfLegend').querySelector('.unit').textContent='Deviation from row average (K)'
  const pal=D.palettes[F.normal[5]]
  rows.replaceChildren()
  visible.forEach((r,i)=>{
   const row=document.createElement('div')
   row.className='perfrow'
   row.dataset.study=r.study
   const vals=[caseName(r),fmt(r.mass,4),fmt(r.peak,3),fmt(r.spread,3)]
   vals.forEach((s,k)=>{
    const el=document.createElement(k?'span':'button')
    el.textContent=s
    if(!k)el.onclick=()=>select(r,cell)
    if(['','mass','peak','spread'][k]===sort.value&&r[sort.value]===visible[0][sort.value])el.className='best'
    row.appendChild(el)
   })
   const tiles=document.createElement('div');tiles.className='perfStrip'
   const m=cases.get(r)
   m.delta[mode].forEach((v,j)=>{
    const el=document.createElement('button')
    const index=Math.min(255,Math.floor((v+bound)*128/bound))
    if(!(index>=0&&index<=255))throw Error('Invalid cell deviation')
    el.style.backgroundColor='rgb('+pal[index].join(',')+')'
    el.setAttribute('aria-label',vals[0]+', cell '+(j+1)+', '+title+', '+fmt(m.sets[mode][j],4)+' K, difference '+signed(v,4)+' K')
    el.onclick=()=>select(r,j)
    el.onkeydown=e=>{
     const arrow={ArrowLeft:[0,-1],ArrowRight:[0,1],ArrowDown:[1,0],ArrowUp:[-1,0]}[e.key]
     if(!arrow)return
     e.preventDefault()
     const target=visible[i+arrow[0]],pos=j+arrow[1]
     if(!target||pos<0||pos>=12)return
     select(target,pos)
     rows.querySelector('[aria-pressed=true]').focus()
    }
    tiles.appendChild(el)
   })
   row.appendChild(tiles);rows.appendChild(row)
  })
  select(visible.includes(chosen)?chosen:visible[0],cell)
 }
 function updateGrid(){
  const saved=mass.value
  const sets=[...new Set(all().map(r=>cases.get(r).total).filter(t=>t>0))].sort((a,b)=>a-b)
  mass.replaceChildren(option('all','All layouts'),...sets.map(t=>option(t,fmt(t*148*115*2698e-9,4)+' kg')))
  if(saved&&[...mass.options].some(o=>o.value===saved))mass.value=saved
  chosen=null;ref=null;redraw()
 }
 grid.onchange=updateGrid
 sort.onchange=mass.onchange=()=>{chosen=null;ref=null;redraw()}
 buttons.forEach((b,i)=>b.onclick=()=>{mode=i;redraw()})
 $('perfA').onchange=e=>{ref=all().find(r=>r.study===e.target.value);readout()}
 $('perfOpen').onclick=()=>{
  if(!studyStarted)designSetup()
  $('studyGrid').value=grid.value
  chooseGrid()
  const pool=candidates()
  $('variant0').value=pool.indexOf(ref)
  $('variant1').value=pool.indexOf(chosen)
  compareMode=true
  visit('design')
 }
 updateGrid()
 return {redraw}
}

// High-resolution finite-volume rankings and volume-centred samples from paired Fluent solves.
const layoutFamilies=/*LAYOUTS*/
const solvedCases=/*CASES*/
let studyStarted=false,choice=0,picked=0,compareMode=false
const family=()=>layoutFamilies[+$('family').value]
const config=()=>family().choices[choice]
function sectionKey(id,lim){
 legend(id,'solid',lim)
 $(id).querySelector('.unit').textContent='Solid temperature (K)'
}
function sectionPlot(id,probe,record,lim){
 const canvas=$(id),ctx=canvas.getContext('2d')
 const e=record.edges,own=record.owner,T=record.T
 const nz=record.z.length-1,z=record.z,offset=e[0],w=e[e.length-1]-offset
 const scale=6,top=0,line=top+115*scale
 canvas.width=Math.round(w*scale);canvas.height=line+32
 const pal=record.delta?D.signColours:D.palettes.heat
 const px=j=>Math.round((e[j]-offset)*scale)
 const py=k=>Math.round(top+(115-z[k])*scale)
 for(let j=0;j<own.length;j++){
  for(let k=0;k<nz;k++){
   const value=T[j*nz+k]
   if(value<lim[0]||value>lim[1])throw Error('Temperature outside the selected colour scale.')
   ctx.fillStyle='rgb('+pal[Math.round(255*(value-lim[0])/(lim[1]-lim[0]))].join(',')+')'
   ctx.fillRect(px(j),py(k+1),px(j+1)-px(j),py(k)-py(k+1))
  }
  if(!own[j]){
   ctx.fillStyle='#ffb678'
   ctx.fillRect(px(j)-1,line+7,px(j+1)-px(j)+2,20)
  }
 }
 let row=canvas.previousElementSibling
 if(!row?.classList.contains('cellNumbers')){
  row=document.createElement('div')
  row.className='cellNumbers'
  row.setAttribute('aria-hidden','true')
  canvas.before(row)
 }
 row.replaceChildren()
 for(let cell=1;cell<=12;cell++){
   const first=own.indexOf(cell),after=own.lastIndexOf(cell)+1
   const tag=document.createElement('span')
   tag.textContent=cell
   tag.style.left=(50*(e[first]+e[after]-2*offset)/w)+'%'
   row.appendChild(tag)
   if(first>0&&own[first-1]!==0){
    ctx.fillStyle='rgba(255,255,255,.48)'
    ctx.fillRect(px(first),top,1.7,line-top)
    ctx.fillStyle='#fafafa'
   }
 }
 const hint=record.cellDelta?'Inspect a cell to read the change relative to case A.':record.delta?'Inspect a cell or sheet to read its temperature change.':record.y===undefined?'Inspect a cell or sheet to read its temperature.':'Point to the section to inspect a control volume.'
 $(probe).textContent=hint
 function at(e0,t){return e0.findIndex(v=>v>t)-1}
 canvas.onpointermove=canvas.onpointerdown=ev=>{
  const [xp,yp]=xy(canvas,ev)
  const i=at(e,xp/scale+offset),k=at(z,115-(yp-top)/scale)
  if(i<0||k<0){$(probe).textContent=hint;return}
  const cell=own[i]
  const xx=(e[i]+e[i+1])*.5,zz=(z[k]+z[k+1])*.5
  const loc=cell?'Cell '+cell:'Aluminium'
  $(probe).textContent=loc+'   ·   '+(record.delta?'ΔT ':'')+fmt(T[i*nz+k],3)+' K   ·   '+(record.cellDelta?'local x '+fmt(xx-28*(cell-1),1):'x '+fmt(xx,1))+' mm, z '+fmt(zz,1)+' mm'
 }
}
function layoutRender(){
 const b=family(),items=b.choices,c=config()
 const result=solveLayout(c.gaps,b.mm)
 for(const k of ['mean','peak','spread','Qbase','ext']){
  if(!(Math.abs(result[k]-c[k])<1e-7))throw Error('The calculated design differs from the stored data.')
 }
 const extent=336+b.budget
 const local={owner:result.owner,T:result.T,edges:result.edges.map(x=>x+(366-extent)/2),z:Array.from({length:49},(_,i)=>115*i/48)}
 const limits=[295,b.budget===6?340:330]
 sectionPlot('layoutPlot','layoutPoint',local,limits)
 sectionKey('layoutKey',limits)
 $('layoutTitle').textContent='Gaps '+c.gaps.join(', ')
 $('spanTitle').textContent=extent+' × 115 mm'
 $('choiceSlide').max=items.length-1
 $('choiceSlide').value=choice
 $('choiceSlide').disabled=items.length<2
 $('choiceNum').textContent=(choice+1)+' / '+items.length
 $('lowest').disabled=choice===0
 $('colPrev').disabled=choice===0
 $('colNext').disabled=choice===items.length-1
 $('mass').textContent=fmt(result.mass,4)+' kg added   /   '+b.count+' sheets   /   '+fmt(b.mm,3).replace(/\.?0+$/,'')+' mm each'
 values('layoutMetrics',[
  ['Cell peak',fmt(result.peak,3)+' K'],['Above minimum peak',fmt(result.peak-items[0].peak,3)+' K'],
  ['Mean cell temperature',fmt(result.mean,2)+' K'],['Spread of means',fmt(result.spread,3)+' K'],
  ['Heat to base',fmt(result.Qbase,2)+' W'],['Heat to air',fmt(result.ext,2)+' W']
 ])
 gapState()
}
function gapState(){
 const gaps=config().gaps,n=gaps.length
 for(const button of list('#gapButtons button')){
  const i=+button.value,occupied=gaps.includes(i)
  button.setAttribute('aria-pressed',occupied)
  button.setAttribute('aria-label','Gap after cell '+i+(occupied?', occupied':', empty'))
  button.classList.toggle('picked',picked===i)
  button.disabled=n===11
 }
 let caption='Select an occupied gap and an empty gap to move a sheet.'
 if(picked)caption=gaps.includes(picked)?'Move the sheet in gap '+picked+' to an empty gap.':'Choose a sheet to move to gap '+picked+'.'
 if(n===11)caption='All eleven gaps are occupied. Choose fewer sheets to compare positions.'
 $('gapHelp').textContent=caption
}
function changeChoice(index){
 picked=0
 choice=clamp(index,0,family().choices.length-1)
 layoutRender()
}
function swapGap(i){
 const a=config().gaps
 if(picked===i){picked=0;gapState();return}
 if(!picked||a.includes(picked)===a.includes(i)){picked=i;gapState();return}
 const rank=family().choices.findIndex(c=>c.gaps.includes(i)!==a.includes(i)&&c.gaps.includes(picked)!==a.includes(picked)&&
   c.gaps.every(j=>j===i||j===picked||a.includes(j)))
 if(rank<0)throw Error('Layout missing from the finite set.')
 changeChoice(rank)
}
function caseName(r){
 const widths=r.widths
 if(!widths.length)return 'Reference'
 if(!widths.every(t=>t===widths[0]))return r.label
 return r.label+'  ·  '+r.gaps.length+' × '+widths[0]+' mm'
}
function candidates(){return solvedCases.filter(s=>s.level===$('studyGrid').value)}
function planeOf(study,layer){
 if(!D.comparison)return study
 const size=study.T.length
 const start=study.offset+layer*size
 const block=get('stacks').subarray(start,start+size)
 if(block.length!==size||layer>=study.layers)throw Error('Invalid comparison section.')
 return {...study,T:block,y:-74+(layer+.5)*148/study.layers}
}
function changeMap(a,b){
 if(!a.z.every((v,k)=>b.z[k]===v)||b.y!==a.y)throw Error('Nonmatching cell layers.')
 const owner=a.owner.filter(x=>x!==0),nz=a.z.length-1
 const index=s=>s.owner.map((t,i)=>t===0?null:i).filter(j=>j!==null)
 const ia=index(a),ib=index(b),nx=owner.length
 if(ib.length!==nx||!owner.every((c,i)=>c===b.owner[ib[i]]))throw Error('Different cell grids.')
 const T=new Float64Array(nx*nz)
 let low=Infinity,high=-Infinity
 for(let i=0;i<nx;i++){
  const ax=a.edges[ia[i]+1]-a.edges[ia[i]],bx=b.edges[ib[i]+1]-b.edges[ib[i]]
  if(Math.abs(ax-bx)>1e-7||Math.abs(ax-336/nx)>1e-7)throw Error('Incompatible cell widths.')
  for(let k=0;k<nz;k++){
   const d=b.T[ib[i]*nz+k]-a.T[ia[i]*nz+k]
   T[i*nz+k]=d;low=Math.min(d,low);high=Math.max(d,high)
  }
 }
 const edges=Array.from({length:nx+1},(_,i)=>336*i/nx)
 return {edges,owner,z:a.z,T,low,high,delta:true,cellDelta:true}
}
function showChange(a,b){
 const view=changeMap(a,b)
 const m=Math.max(Math.abs(view.low),Math.abs(view.high))
 const scale=m>5?1:m>.5?10:100
 const bound=Math.max(.01,Math.ceil(m*scale)/scale)
 sectionPlot('cellDiff','cellDiffProbe',view,[-bound,bound])
 legend('cellDiffKey','normal',[-bound,bound])
 $('cellDiffKey').querySelector('.unit').textContent='Cell temperature change (K)'
 $('diffTitle').textContent='B minus A   ·   y = '+fmt(a.y,2)+' mm'
 $('differenceRead').textContent='The local change spans '+fmt(view.low,3)+' to '+fmt(view.high,3)+' K. The whole-stack peak changes by '+fmt(b.peak-a.peak,3)+' K.'
}
function pairRender(){
 const pool=candidates()
 const layer=+$('slabIndex').value
 const a=planeOf(pool[+$('variant0').value],layer),b=planeOf(pool[+$('variant1').value],layer)
 $('scanSlab').hidden=!D.comparison
 $('slabLevel').textContent='Layer '+(layer+1)+' / '+a.layers+'   ·   y = '+fmt(a.y,2)+' mm'
 $('slabDown').disabled=layer===0
 $('slabUp').disabled=layer===a.layers-1
 if($('cellDelta').open)showChange(a,b)
 if(a.y!==b.y)throw Error('Inconsistent sampling planes.')
 const lim=r=>[294,Math.ceil(r.peak/5)*5]
 const both=[294,Math.max(lim(a)[1],lim(b)[1])]
 $('designPlane').textContent='Cell layer at y = '+fmt(a.y,2)+' mm   ·   115 mm high   ·   0.128 m/s at each inlet'
 ;[a,b].forEach((sol,j)=>{
  const limits=$('sameScale').checked?both:lim(sol)
  const variable=sol.widths.some(t=>t!==sol.widths[0])
  $('gauges'+j).textContent=variable?'Sheets (mm)  ·  '+sol.widths.map(t=>fmt(t,2)).join(', '):
    sol.gaps.length?'Gaps after cells '+sol.gaps.join(', '):'Twelve cells in direct contact'
  sectionPlot('case'+j,'caseProbe'+j,sol,limits)
  sectionKey('caseKey'+j,limits)
 })
 $('colA').textContent='A'
 $('colB').textContent='B'
 const items=[['Added aluminium','kg','mass',4],['Peak cell temperature','K','peak',3],['Mean cell temperature','K','mean',3],
  ['Spread of cell means','K','spread',3],['Plate maximum','K','plate',3],['Heat via sheet feet','W','foot',3],
  ['Coolant heat uptake','W','q',3],['Mixed outlet','K','mix',4],['Static drop','Pa','drop',2]]
 $('resultRows').innerHTML=items.map(([text,unit,key,d])=>{
  const delta=b[key]-a[key]
  return '<tr><td>'+text+' <small>('+unit+')</small></td><td>'+fmt(a[key],d)+'</td><td>'+fmt(b[key],d)+'</td><td>'+
   (Number(delta.toFixed(d))>0?'+':'')+fmt(delta,d)+'</td></tr>'
 }).join('')
}
function chooseGrid(){
 const pool=candidates()
 const n=pool[0].layers||2
 $('slabIndex').max=n-1
 $('slabIndex').value=n/2-1
 const best=pool.reduce((k,c,j)=>c.peak<pool[k].peak?j:k,0)
 for(let id=0;id<2;id++){
   const sel=$('variant'+id)
   sel.replaceChildren(...pool.map((c,i)=>option(i,(id?'B':'A')+'  /  '+caseName(c))))
   sel.selectedIndex=id?best:0
 }
 pairRender()
}
function designSetup(){
 for(const [idx,a] of layoutFamilies.entries()){
  const t=fmt(a.mm,3).replace(/\.?0+$/,'')
  $('family').appendChild(option(idx,a.budget+' mm total  ·  '+a.count+' × '+t+' mm'))
 }
 $('family').selectedIndex=0
 $('family').onchange=()=>changeChoice(0)
 $('choiceSlide').oninput=e=>changeChoice(+e.target.value)
 $('colPrev').onclick=()=>changeChoice(choice-1)
 $('colNext').onclick=()=>changeChoice(choice+1)
 $('lowest').onclick=()=>changeChoice(0)
 for(let k=1;k<=11;k++){
  const b=document.createElement('button')
  b.value=k;b.textContent=k;b.onclick=()=>swapGap(k)
  $('gapButtons').appendChild(b)
 }
 for(const name of ['fine','medium','coarse']){
   if(solvedCases.filter(s=>s.level===name).length>1)$('studyGrid').appendChild(option(name,name[0].toUpperCase()+name.slice(1)))
 }
 $('studyGrid').selectedIndex=0
 $('studyGrid').onchange=chooseGrid
 $('slabIndex').oninput=pairRender
 $('slabReset').onclick=()=>{$('slabIndex').value=(+$('slabIndex').max-1)/2;pairRender()}
 $('slabDown').onclick=()=>{$('slabIndex').stepDown();pairRender()}
 $('slabUp').onclick=()=>{$('slabIndex').stepUp();pairRender()}
 $('cellDelta').ontoggle=()=>{if($('cellDelta').open)pairRender()}
 $('variant0').onchange=$('variant1').onchange=$('sameScale').onchange=pairRender
 $('screenMode').onclick=()=>{compareMode=false;showDesign()}
 $('fluentMode').onclick=()=>{compareMode=true;showDesign()}
 studyStarted=true
 chooseGrid()
}
function showDesign(){
 if(!studyStarted)designSetup()
 $('screenMode').setAttribute('aria-pressed',!compareMode)
 $('fluentMode').setAttribute('aria-pressed',compareMode)
 $('placement').hidden=compareMode
 $('comparison').hidden=!compareMode
 if(compareMode)pairRender()
 else layoutRender()
}
