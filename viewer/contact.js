const heatSystem=/*THERMALDATA*/
let baseModel,baseSolution,baseTemp,basePeak,baseIndex
let baseCooling=true,baseCell=7
function setupContact(){
 if(baseModel)return
 baseModel=makeConductor(heatSystem)
 const ref=get('solid'),baseline=baseModel.solve(baseModel.boundary)
 for(let j=0;j<ref.length;j++){
  if(Math.abs(ref[j]+293.15-baseline[j])>1e-7)throw Error('Contact data and reference solution differ.')
 }
 D.palettes.cool=heatSystem.palette
 F.cool=['Temperature decrease','K',-1,1,4,'cool',0]
 F.milli=['Temperature decrease','mK',-3,3,3,'cool',0]
 F.narrowK=['Temperature decrease','K',0,1,4,'wall',0]
 F.narrowmK=['Temperature decrease','mK',0,100,3,'wall',0]
 $('baseMiniKey').querySelector('div').style.background='linear-gradient(90deg,'+D.palettes.heat.map(v=>'rgb('+v.join(',')+')').join(',')+')'
 F.absolute=['Cell temperature','K',293.15,385,4,'heat',0]
 for(let n=1;n<=12;n++){
  const b=document.createElement('button')
  b.textContent=n;b.setAttribute('aria-label','Cell '+n)
  b.onclick=()=>{baseCell=n;applyBase()}
  $('baseButtons').appendChild(b)
 }
 $('baseMode').onchange=()=>configureBase()
 $('baseAmount').oninput=applyBase
 $('baseLayer').oninput=displayBase
 $('baseTop').onclick=()=>{$('baseLayer').value=baseIndex;displayBase()}
 $('baseBottom').onclick=()=>{$('baseLayer').value=0;displayBase()}
 $('baseReset').onclick=()=>{$('baseMode').value='even';baseCell=7;baseCooling=true;$('baseLayer').value=D.hottest[0]+1;configureBase()}
 $('decrease').onclick=()=>{baseCooling=true;displayBase()}
 $('absolute').onclick=()=>{baseCooling=false;displayBase()}
 configureBase()
}
function configureBase(){
 const key=$('baseMode').value
 const [low,high,step,val,title,text]={
  even:[0,100,1,100,'Smoothing','Reduce local departures from the original mean. At 100% every base face is held at '+fmt(baseModel.average,3)+' K.'],
  foot:[0,1,.05,1,'Local decrease','Cool only the base of one cell by the selected amount. Choose a cell number below or tap the large section.'],
  uniform:[293.15,300,.05,293.15,'Temperature','Set the whole base to one temperature. The lower endpoint represents an ideal surface at the liquid inlet temperature.']
 }[key]
 $('baseInstruction').textContent=text
 $('baseSelect').hidden=key!=='foot'
 Object.assign($('baseAmount'),{min:low,max:high,step:step,value:val})
 $('baseLabel').textContent=title
 applyBase()
}
function applyBase(){
 const key=$('baseMode').value,val=+$('baseAmount').value
 $('baseOutput').textContent=key==='even'?val+'%':fmt(val,2)+' K'
 for(const b of $('baseButtons').children)b.setAttribute('aria-pressed',+b.textContent===baseCell)
 baseTemp=baseModel.prescribe(key,val,baseCell)
 baseSolution=baseModel.solve(baseTemp)
 basePeak=extrema(baseSolution)[1]
 baseIndex=Math.floor(baseSolution.indexOf(basePeak)/(72*34))+1
 const span=extrema(baseTemp)
 $('baseSpan').textContent=fmt(span[1]-span[0],3)+' K range'
 drawBaseGrid('baseMini',baseTemp,'absolute',[293.15,300])
 const gain=M.t_peak-basePeak,s=baseTemp.reduce((a,b)=>a+b,0)/baseTemp.length
 values('baseStats',[['Base mean',fmt(s,3)+' K'],['Original peak',fmt(M.t_peak,4)+' K'],['New peak',fmt(basePeak,4)+' K'],
       ['Peak decrease',fmt(gain,4)+' K'],['Peak height',fmt(pos(2,baseIndex-1),2)+' mm']])
 displayBase()
}
function drawBaseGrid(id,arr,key,lim){
 const canvas=$(id),ct=canvas.getContext('2d'),pal=D.palettes[F[key][5]]
 const w=canvas.width/72,h=canvas.height/34
 for(let j=0;j<arr.length;j++){
   if(!(arr[j]>=lim[0]-1e-8&&arr[j]<=lim[1]+1e-8))throw Error('Base calculation outside scale.')
   const p=clamp(Math.round(255*(arr[j]-lim[0])/(lim[1]-lim[0])),0,255)
   ct.fillStyle='rgb('+pal[p].join(',')+')'
   const x=j%72,y=33-Math.floor(j/72)
   const xo=Math.round(w*x),yo=Math.round(h*y)
   ct.fillRect(xo,yo,Math.round(w*(x+1))-xo,Math.round(h*(y+1))-yo)
 }
 ct.lineWidth=1.65;ct.strokeStyle='rgba(255,255,255,.6)'
 for(let i=1;i<12;i++){
   ct.beginPath();ct.moveTo(w*6*i,0);ct.lineTo(w*6*i,canvas.height);ct.stroke()
 }
 if($('baseMode').value==='foot'){
  ct.strokeStyle='#ffb678';ct.lineWidth=4;ct.strokeRect((baseCell-1)*w*6+2,2,w*6-4,canvas.height-4)
 }
}
function displayBase(){
 const k=+$('baseLayer').value,Nxy=72*34
 const data=k?baseSolution.subarray((k-1)*Nxy,k*Nxy):baseTemp
 const ref=k?get('solid').subarray((k-1)*Nxy,k*Nxy).map(x=>x+293.15):baseModel.boundary
 const delta=ref.map((t,i)=>t-data[i])
 const val=baseCooling?delta.slice():data
 const [lo,hi]=extrema(val)
 const z=k?fmt(pos(2,k-1),2)+' mm':'0 mm'
 let lim,field
 if(baseCooling){
  let g=Math.max(Math.abs(lo),Math.abs(hi))
  if(g<.05){
   field='milli';g*=1000
   for(let i=0;i<val.length;i++)val[i]*=1000
  }else field='cool'
  const step=g>1?.1:.01
  const limit=Math.max(step,Math.ceil(g/step)*step)
  lim=[-limit,limit]
  if(lo>1e-7&&hi-lo<.75*hi&&hi-lo>1e-9){
   const [a,b]=extrema(val)
   const resolution=Math.pow(10,Math.floor(Math.log10(b-a))-1)
   lim=[Math.floor(a/resolution)*resolution,Math.ceil(b/resolution)*resolution]
   field=field==='milli'?'narrowmK':'narrowK'
  }
 }else{
  field='absolute';lim=[Math.floor(lo*10)/10,Math.ceil(hi*10)/10]
  if(lim[1]-lim[0]<.01)lim=[lim[0]-.1,lim[1]+.1]
 }
 $('decrease').setAttribute('aria-pressed',baseCooling)
 $('absolute').setAttribute('aria-pressed',!baseCooling)
 $('baseBottom').disabled=k===0;$('baseTop').disabled=k===baseIndex
 $('baseLevel').textContent=z
 $('basePlane').textContent=k?'Horizontal section at '+z:'Contact surface'
 drawBaseGrid('baseCanvas',val,field,lim)
 legend('baseLegend',field,lim)
 if(!k&&!baseCooling)$('baseLegend').querySelector('.unit').textContent='Base temperature (K)'
 $('baseAt').textContent='Point to a location to compare the original and calculated values.'
 const canvas=$('baseCanvas')
 function picked(e){
  const [a,b]=xy(canvas,e)
  const i=clamp(Math.floor(a*72/canvas.width),0,71),j=33-clamp(Math.floor(b*34/canvas.height),0,33)
  return [i+72*j,Math.floor(i/6)+1]
 }
 function inspect(e){
  const [n,cell]=picked(e)
  $('baseAt').textContent='Cell '+cell+'   ·   Original '+fmt(ref[n],4)+' K   ·   New '+fmt(data[n],4)+' K   ·   Cooling '+fmt(delta[n],5)+' K'
 }
 canvas.onpointermove=inspect
 canvas.onpointerdown=e=>{
  if($('baseMode').value==='foot'){
   baseCell=picked(e)[1]
   applyBase()
   canvas.onpointermove(e)
  }else inspect(e)
 }
}
