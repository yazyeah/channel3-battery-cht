let gaugeSetup=false,gaugeCase=0,gaugeDonor=-1,gaugeLookup,gaugeCloud,gaugeCurrent=0
let changeShown=false,gaugeEqual,gaugeHighlight=false,gaugeHighlightCode=-1
let gaugePointer=0,gaugeProjection,gaugeBase,gaugeSelected
const gaugeInfo=()=>D.gauges[gaugeCase]
const gaugePlot=$('gaugeChart')
function gaugeChartBase(){
 const context=gaugePlot.getContext('2d')
 context.clearRect(0,0,gaugePlot.width,gaugePlot.height)
 let xlo=Infinity,xhi=-Infinity,yhi=0
 const scope=gaugeHighlight?[...gaugeInfo().active,gaugeCurrent]:null
 for(let i=0;i<gaugeCloud.length;i+=6){
  if(scope&&!scope.includes(i/6))continue
  const x=gaugeCloud[i+1]
  xlo=Math.min(xlo,x);xhi=Math.max(xhi,x);yhi=Math.max(yhi,gaugeCloud[i+2])
 }
 const m=gaugeHighlight?100:10,margin=gaugeHighlight ? .01 : .03
 xlo=Math.floor(m*(xlo-margin))/m
 xhi=Math.ceil(m*(xhi+margin))/m
 yhi=Math.ceil(m*(yhi+margin))/m
 const x0=165,y0=35,w=858,h=630,low=y0+h
 const project=i=>[x0+w*(gaugeCloud[6*i+1]-xlo)/(xhi-xlo),low-h*gaugeCloud[6*i+2]/yhi]
 gaugeProjection=project
 gaugeHighlightCode=gaugeCurrent
 context.save();context.lineWidth=1.8
 context.font='35px "Times New Roman", Times, serif'
 for(let i=0;i<=4;i++){
  const x=x0+w*i/4,y=low-h*i/4
  context.beginPath();context.strokeStyle='#292e33';context.moveTo(x,low);context.lineTo(x,y0)
  context.moveTo(x0,y);context.lineTo(x0+w,y);context.stroke()
  context.fillStyle='#d5d8da';context.textAlign='center'
  context.fillText(fmt(xlo+(xhi-xlo)*i/4,2),x,low+48)
  context.textAlign='right';context.fillText(fmt(yhi*i/4,2),x0-16,y+12)
 }
 context.textAlign='center';context.fillStyle='white'
 context.font='40px "Times New Roman", Times, serif'
 context.fillText('Peak temperature (K)',x0+w/2,low+111)
 context.save();context.translate(45,y0+h/2);context.rotate(-Math.PI/2)
 context.fillText('Spread of means (K)',0,0);context.restore()
 context.lineWidth=2.4;context.strokeStyle='#dcdfe1'
 context.beginPath();context.moveTo(x0,y0);context.lineTo(x0,low);context.lineTo(x0+w,low);context.stroke()
 context.fillStyle='rgba(147,193,227,.41)'
 for(let i=0;i<gaugeInfo().count;i++){
  const [x,y]=project(i)
  if(x<x0||y<y0||x>x0+w||y>low)continue
  context.fillRect(x-2.7,y-2.7,5.4,5.4)
 }
 for(const i of gaugeInfo().active){
  context.fillStyle='#fff';context.beginPath();context.arc(...project(i),8,0,Math.PI*2);context.fill()
 }
 context.restore()
 gaugeBase=context.getImageData(0,0,gaugePlot.width,gaugePlot.height)
}
function gaugeTargets(){
 const info=gaugeInfo()
 const {steps,widths}=gaugeSelected
 const size=fmt(info.nominal*.05,2)
 $('gaugeStep').textContent=size+' mm per move'
 list('#gaugeButtons button').forEach((b,j)=>{
  b.disabled=gaugeDonor<0?steps[j]===0:steps[j]===8&&j!==gaugeDonor
  b.setAttribute('aria-pressed',gaugeDonor===j)
  b.innerHTML='<span>Gap '+alternating[j]+'</span><b>'+fmt(widths[j],2)+'</b>'
  b.setAttribute('aria-label','Sheet after cell '+alternating[j]+', '+fmt(widths[j],2)+' millimetres')
 })
 $('gaugeHint').textContent=gaugeDonor<0?'Thicknesses are in mm. Select the sheet to thin, then the sheet to thicken.':
    'Select the sheet to receive '+size+' mm. Select gap '+alternating[gaugeDonor]+' again to cancel.'
}
function gaugeMove(j){
 if(gaugeDonor===j)gaugeDonor=-1
 else if(gaugeDonor<0)gaugeDonor=j
 else{
  const v=gaugeSteps(gaugeCloud[6*gaugeCurrent])
  v[gaugeDonor]--;v[j]++
  const id=gaugeLookup.get(gaugeCode(v))
  if(id===undefined)throw Error('Missing feasible gauge configuration.')
  selectGauges(id)
  return
 }
 gaugeTargets()
}
function gaugeSection(){
 const inf=gaugeInfo(),a=gaugeSelected.record
 const view={owner:a.owner,T:a.T,edges:a.edges.map(x=>x+15-inf.total_mm/2),z:Array.from({length:49},(_,i)=>115*i/48)}
 $('gaugeAbs').setAttribute('aria-pressed',!changeShown)
 $('gaugeDif').setAttribute('aria-pressed',changeShown)
 $('gaugeDeltaText').hidden=!changeShown
 if(changeShown){
  view.delta=true
  view.T=a.T.map((x,i)=>x-gaugeEqual.T[i])
  let bound=0
  for(const t of view.T)bound=Math.max(bound,Math.abs(t))
  bound=Math.max(.05,Math.ceil(bound*20)/20)
  sectionPlot('gaugeField','gaugeProbe',view,[-bound,bound])
  legend('gaugeKey','normal',[-bound,bound])
  $('gaugeKey').querySelector('.unit').textContent='Temperature change (K)'
 }else{
  sectionPlot('gaugeField','gaugeProbe',view,inf.tRange)
  sectionKey('gaugeKey',inf.tRange)
 }
}
function selectGauges(index){
 const inf=gaugeInfo(),current=gaugeResult(inf,gaugeCloud,index,solveLayout)
 gaugeSelected=current;gaugeCurrent=index;gaugeDonor=-1
 const a=current.record
 gaugeSection()
 if(gaugeHighlight&&gaugeHighlightCode!==index)gaugeChartBase()
 gaugeTargets()
 const ctx=gaugePlot.getContext('2d')
 ctx.putImageData(gaugeBase,0,0)
 const loc=gaugeProjection(index)
 ctx.beginPath();ctx.arc(...loc,22,0,Math.PI*2)
 ctx.strokeStyle='#090909';ctx.lineWidth=12;ctx.stroke()
 ctx.strokeStyle='#ffb678';ctx.lineWidth=7;ctx.stroke()
 const active=inf.active.indexOf(index)
 if(active>=0)gaugePointer=active
 else{
  gaugePointer=0
  for(const [k,i] of inf.active.entries()){
   const point=gaugeProjection(i),prev=gaugeProjection(inf.active[gaugePointer])
   if(Math.hypot(point[0]-loc[0],point[1]-loc[1])<Math.hypot(prev[0]-loc[0],prev[1]-loc[1]))gaugePointer=k
  }
 }
 $('gaugeFrontier').max=inf.active.length-1
 $('gaugeFrontier').value=gaugePointer
 $('gaugeBack').disabled=active===0;$('gaugeForward').disabled=active===inf.active.length-1
 $('onFrontier').textContent=(active<0?'Nearest  ·  ':'')+(gaugePointer+1)+' / '+inf.active.length
 list('#gaugePresets button').forEach(b=>b.setAttribute('aria-pressed',gaugePreset(inf,b.dataset.choice)===index))
 const base=inf.targets.uniform*6,delta=a.peak-gaugeCloud[base+1]
 values('gaugeStats',[['Peak',fmt(a.peak,3)+' K'],['Change from equal',fmt(delta,3)+' K'],
   ['Spread of means',fmt(a.spread,3)+' K'],['Mean temperature',fmt(a.mean,3)+' K'],
   ['Heat to base',fmt(a.Qbase,3)+' W'],['Added mass',fmt(a.mass,4)+' kg']])
 if($('sensitivity').open)showSensitivity()
}
function gaugeStepBy(k){
 const a=gaugeInfo().active
 const on=a.includes(gaugeCurrent)
 selectGauges(a[clamp(gaugePointer+(on?k:0),0,a.length-1)])
}
let jointIndex
function gaugePreset(info,name){return name==='joint'?jointIndex:info.targets[name]}
function findJoint(info){
 const c=gaugeCloud,eq=6*info.targets.uniform
 const p=c[eq+1],s=c[eq+2],dp=p-c[6*info.targets.min_peak+1],ds=s-c[6*info.targets.min_spread+2]
 let best=-Infinity,k=0
 for(let i=0;i<info.count;i++){
  const gain=Math.min((p-c[6*i+1])/dp,(s-c[6*i+2])/ds)
  if(gain>best){best=gain;k=i}
 }
 if(best<=0||!info.active.includes(k))throw Error('Inconsistent trade-off front')
 $('gaugeJointP').textContent=fmt(100*(p-c[k*6+1])/dp,1)+'%'
 $('gaugeJointS').textContent=fmt(100*(s-c[k*6+2])/ds,1)+'%'
 jointIndex=k
}
function chooseGauges(){
 const info=gaugeInfo()
 gaugeCloud=get(info.field)
 gaugeLookup=new Map()
 for(let i=0;i<info.count;i++)gaugeLookup.set(gaugeCloud[i*6],i)
 findJoint(info)
 if(gaugeLookup.size!==info.count)throw Error('Missing thickness combinations.')
 $('pointCount').textContent=info.count.toLocaleString('en-US')
 gaugeCurrent=info.targets.min_peak
 gaugeEqual=gaugeResult(info,gaugeCloud,info.targets.uniform,solveLayout).record
 gaugeChartBase();selectGauges(gaugeCurrent)
}
function showGauges(){
 if(!gaugeSetup){
  $('gaugeBudget').replaceChildren(...D.gauges.map((r,i)=>option(i,r.total_mm+' mm total  ·  '+fmt(r.total_mm*.001*.148*.115*2698,4)+' kg')))
  $('gaugeBudget').selectedIndex=0
  $('gaugeBudget').onchange=e=>{gaugeCase=+e.target.value;chooseGauges()}
  $('gaugeAbs').onclick=()=>{changeShown=false;gaugeSection()}
  $('gaugeDif').onclick=()=>{changeShown=true;gaugeSection()}
  $('gaugeFocus').checked=false
  $('gaugeFocus').onchange=e=>{gaugeHighlight=e.target.checked;gaugeChartBase();selectGauges(gaugeCurrent)}
  $('gaugeBack').onclick=()=>gaugeStepBy(-1);$('gaugeForward').onclick=()=>gaugeStepBy(1)
  $('gaugeFrontier').oninput=e=>selectGauges(gaugeInfo().active[+e.target.value])
  list('#gaugePresets button').forEach(b=>b.onclick=()=>selectGauges(gaugePreset(gaugeInfo(),b.dataset.choice)))
  for(let i=0;i<6;i++){
   const b=document.createElement('button');b.onclick=()=>gaugeMove(i);$('gaugeButtons').appendChild(b)
  }
  gaugePlot.onclick=e=>{
   const [a,b]=xy(gaugePlot,e)
   let closest=Infinity,id=0
   for(let i=0;i<gaugeInfo().count;i++){
    const [x,y]=gaugeProjection(i),d=(a-x)**2+(b-y)**2
    if(x<165||x>1023||y<35||y>665)continue
    if(d<closest){id=i;closest=d}
   }
   selectGauges(id)
  }
  $('sensitivity').ontoggle=()=>{if($('sensitivity').open)showSensitivity()}
  $('sensBestP').onclick=()=>selectGauges(bestWorst()[0])
  $('sensBestS').onclick=()=>selectGauges(bestWorst()[1])
  $('sensPeak').onclick=()=>{sensMetric=1;showSensitivity()}
  $('sensSpread').onclick=()=>{sensMetric=2;showSensitivity()}
  $('gaugeCompare').onclick=()=>{compareMode=true}
  chooseGauges();gaugeSetup=true
 }else selectGauges(gaugeCurrent)
}

const leastWorst=[]
let sensMetric=1
function bestWorst(){
 if(leastWorst[gaugeCase])return leastWorst[gaugeCase]
 const chosen=[null,null],scores=[null,null]
 function better(next,prior){
  if(prior===null)return true
  for(let j=0;j<next.length;j++)if(next[j]!==prior[j])return next[j]<prior[j]
  return false
 }
 let centres=0
 const data=gaugeCloud
 for(let index=0;index<data.length/6;index++){
  const code=data[6*index],steps=gaugeSteps(code)
  if(steps.some(x=>x===0||x===8))continue
  centres++
  let top=data[6*index+1],widest=data[6*index+2]
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(i!==j){
   const moved=gaugeLookup.get(code-9**i+9**j)
   if(moved===undefined)throw Error('Missing neighbour.')
   top=Math.max(top,data[6*moved+1])
   widest=Math.max(widest,data[6*moved+2])
  }
  const next=[[top,widest,data[6*index+1],data[6*index+2],...steps],
              [widest,top,data[6*index+2],data[6*index+1],...steps]]
  for(let k=0;k<=1;k++)if(better(next[k],scores[k])){
   chosen[k]=index;scores[k]=next[k]
  }
 }
 if(centres!==9331)throw Error('Incorrect number of complete neighbourhoods.')
 leastWorst[gaugeCase]=chosen
 return chosen
}
function sensCases(){
 const all=[],data=gaugeCloud,base=6*gaugeCurrent,code=data[base],v=gaugeSteps(code)
 const worst=[data[base+1],data[base+2]]
 for(let i=0;i<6;i++)for(let j=0;j<6;j++){
  if(i===j||v[i]===0||v[j]===8)continue
  const moved=gaugeLookup.get(code-9**i+9**j)
  if(moved===undefined)throw Error('No permitted transfer found.')
  const peak=data[6*moved+1],spread=data[6*moved+2]
  worst[0]=Math.max(worst[0],peak)
  worst[1]=Math.max(worst[1],spread)
  all.push({i,j,moved,peak,spread,shift:1000*(data[6*moved+sensMetric]-data[base+sensMetric])})
 }
 return {all,worst}
}
function showSensitivity(){
 const info=gaugeInfo(),selected=bestWorst(),{all,worst}=sensCases()
 const range=Math.max(1,...all.map(n=>Math.abs(n.shift)))
 const key=sensMetric===1?'peak':'spread'
 $('sensPeak').setAttribute('aria-pressed',sensMetric===1)
 $('sensSpread').setAttribute('aria-pressed',sensMetric===2)
 $('sensBestP').setAttribute('aria-pressed',gaugeCurrent===selected[0])
 $('sensBestS').setAttribute('aria-pressed',gaugeCurrent===selected[1])
 $('sensGuide').textContent='Move '+fmt(.05*info.nominal,2)+' mm from a row to a column. The numbers give the change in '+key+' in mK. Select a number to make that transfer.'
 const t=$('sensGrid')
 t.replaceChildren()
 const tr=t.createTHead().insertRow()
 for(const v of ['Gap',...alternating]){
  const th=document.createElement('th')
  th.scope='col';th.textContent=v;tr.appendChild(th)
 }
 const tbody=t.createTBody()
 for(let i=0;i<6;i++){
  const row=tbody.insertRow(),th=document.createElement('th')
  th.textContent=alternating[i];th.scope='row';row.appendChild(th)
  for(let j=0;j<6;j++){
   const td=row.insertCell()
   const test=all.find(q=>q.i===i&&q.j===j)
   if(!test){td.textContent=i===j?'–':'×';continue}
   const b=document.createElement('button'),m=test.shift,rounded=Math.round(m)
   const k=m<0?'42,106,157':'156,69,34'
   b.style.setProperty('--cell','rgba('+k+','+(.22+.72*Math.abs(m)/range)+')')
   b.textContent=rounded===0?'0':(rounded>0?'+':'−')+Math.abs(rounded)
   b.dataset.high=test[key]===worst[sensMetric-1]?'true':'false'
   b.title='Gap '+alternating[i]+' to '+alternating[j]+' · '+fmt(m,2)+' mK'
   b.setAttribute('aria-label',b.title)
   b.onclick=()=>selectGauges(test.moved)
   b.onfocus=b.onmouseenter=()=>{$('sensRead').textContent=b.title+'  ·  Peak '+fmt(test.peak,3)+' K  ·  Spread '+fmt(test.spread,3)+' K'}
   td.appendChild(b)
  }
 }
 $('sensRead').textContent='Blue lowers the selected value. Orange raises it. A cross marks a thickness limit.'
 $('sensStatus').textContent=all.length+' of 30 transfers are possible. Including no change, the highest peak is '+fmt(worst[0],3)+' K and the largest spread is '+fmt(worst[1],3)+' K.'+(all.length<30?' This allocation lies on a thickness limit.':'')
 $('sensWidths').textContent='Current thicknesses in mm   ·   '+gaugeSelected.widths.map(x=>fmt(x,2)).join('   ·   ')
}
