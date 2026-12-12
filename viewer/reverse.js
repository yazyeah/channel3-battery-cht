// Pressure-corrected fluxes through internal Fluent faces. Stations are
// [s, x, y, tangent x, tangent y, net (kg/s), upstream (kg/s), area %].
let reversePassage=1, reverseIndex=D.planes[1].peak, stackShown=false, reverseHit=null, reversePick=null
const mapView=$('reverseMap'), mapDisc=$('reverseDisc')
const blueKeys=['#384758','#638ca9','#93d7f5','#ffdfb5','#ffa153']
const cssRamp=items=>'linear-gradient(90deg,'+items.join(',')+')'
function toneBeta(percent){
 const pos=clamp(percent,0,1)*(blueKeys.length-1),i=Math.min(blueKeys.length-2,Math.floor(pos))
 let rgb=[1,3,5].map(k=>{
  const c=blueKeys.slice(i,i+2).map(s=>parseInt(s.substring(k,k+2),16))
  return Math.round(c[0]+(c[1]-c[0])*(pos-i))
 })
 return 'rgb('+rgb.join(',')+')'
}
function drawBeta(){
 const ctx=mapView.getContext('2d')
 ctx.save()
 ctx.clearRect(0,0,mapView.width,mapView.height)
 ctx.font='32px "Times New Roman", Times, serif'
 ctx.lineCap='butt'
 for(const {k,stations} of D.planes){
  ctx.fillStyle='#f9f9f9';ctx.fillText(k,4*stations[0][1]+26,30)
  for(let j=0;j<stations.length;j++){
   const r=stations[j],a=stations[j-1],b=stations[j+1]
   const point=(p,sign)=>{
    const u=p?.[3]??r[3],v=p?.[4]??r[4]
    const x=p?.[1]??r[1],y=p?.[2]??(j===0?79:-79)
    const mid=p ? .5 : 1
    return planToScreen(r[1]+mid*(x-r[1])-2.5*sign*(r[4]+v),r[2]+mid*(y-r[2])+2.5*sign*(r[3]+u))
   }
   ctx.beginPath();ctx.moveTo(...point(a,1));ctx.lineTo(...point(b,1))
   ctx.lineTo(...point(b,-1));ctx.lineTo(...point(a,-1));ctx.closePath()
   ctx.fillStyle=ctx.strokeStyle=toneBeta(100*r[6]/r[5])
   ctx.lineWidth=1.1;ctx.fill();ctx.stroke()
  }
 }
 const r=D.planes[reversePassage].stations[reverseIndex]
 const [x,y]=planToScreen(r[1],r[2]),[tx,ty]=[r[3],-r[4]]
 for(const [col,w] of [['#020303',10],['#ffffff',5]]){
  ctx.strokeStyle=col;ctx.lineWidth=w
  ctx.beginPath();ctx.moveTo(x-38*ty,y+38*tx);ctx.lineTo(x+38*ty,y-38*tx);ctx.stroke()
  arrow(ctx,x-16*tx,y-16*ty,x+32*tx,y+32*ty,col,w)
 }
 ctx.restore()
 reversePick=(x,y)=>{
  let d=Infinity
  D.planes.forEach(({stations},k)=>stations.forEach((v,i)=>{
   const r=(4*v[1]-x)**2+(4*(79-v[2])-y)**2
   if(r<d){d=r;reversePassage=k;reverseIndex=i}
  }))
 }
}
function stackIndices(group,j){
 const s=group.stations,target=s[j][0],step=12
 const before=clamp(2,4-Math.floor((s.at(-1)[0]-target)/step),Math.floor((target-s[0][0])/step))
 return Array.from({length:5},(_,i)=>{
  const q=target+(i-before)*step
  let k=0
  for(let n=1;n<s.length;n++)if(Math.abs(s[n][0]-q)<Math.abs(s[k][0]-q))k=n
  return k
 })
}
function drawStack(){
 // Orthographic projection, one rigid camera and one physical scale for all
 // five cuts. Pick a camera that keeps the planes near a bend visible.
 const group=D.planes[reversePassage],ids=stackIndices(group,reverseIndex)
 const stations=ids.map(i=>group.stations[i])
 const axis=stations[2],phi=Math.atan2(axis[4],axis[3])
 const discCoords=get('disc'),scalars=get('normal'),count=D.per
 const points=new Float32Array(count*12*5),indices=new Uint32Array(count*5)
 let best=-Infinity,view=0
 for(const side of [-1,1]){
  for(let k=23;k<=50;k++){
   const beta=phi+side*k*Math.PI/180
   const score=Math.min(...stations.map(r=>Math.abs(-Math.sin(beta)*r[3]+Math.cos(beta)*r[4])))-.010*Math.abs(k-31)
   if(score>best){best=score;view=beta}
  }
 }
 const h=Math.cos(view),g=Math.sin(view),a=.60,b=.80
 function projectSection(rec,n,z){
  const dx=rec[1]-axis[1]-rec[4]*n,dy=rec[2]-axis[2]+rec[3]*n
  const e=-dx*g+dy*h
  return [dx*h+dy*g,-a*e-b*z,-b*e+a*z]
 }
 let lowX=Infinity,lowY=Infinity,highX=-Infinity,highY=-Infinity
 for(let i=0;i<5;i++){
  for(let j=0;j<count;j++){
   indices[i*count+j]=group.offset+ids[i]*count+j
   for(let m=0;m<4;m++){
    const u=8*j+2*m
    const xyz=projectSection(stations[i],discCoords[u],discCoords[u+1])
    const ijk=(i*count+j)*12+3*m
    points.set(xyz,ijk)
    lowX=Math.min(lowX,xyz[0]);highX=Math.max(highX,xyz[0])
    lowY=Math.min(lowY,xyz[1]);highY=Math.max(highY,xyz[1])
   }
  }
 }
 const scale=Math.min(1280/(highX-lowX),535/(highY-lowY))
 const offset=[732-(lowX+highX)*scale*.5,316-(lowY+highY)*scale*.5]
 for(let i=0;i<points.length;i+=3){points[i]=points[i]*scale+offset[0];points[i+1]=points[i+1]*scale+offset[1]}
 const pick=paint(mapView,points,scalars,'normal',indices)
 reversePick=(x,y)=>{const face=pick(x,y);if(face>=0)reverseIndex=ids[Math.floor(face/count)]}
 const ctx=mapView.getContext('2d')
 const screen=(r,n,z)=>projectSection(r,n,z).slice(0,2).map((v,i)=>v*scale+offset[i])
 ctx.save()
 for(let q=0;q<8;q++){
  const n=5*Math.cos(q*Math.PI/4),z=5*Math.sin(q*Math.PI/4)
  ctx.beginPath()
  for(let j=ids[0];j<=ids[4];j++){
   const p=screen(group.stations[j],n,z)
   if(j===ids[0])ctx.moveTo(...p);else ctx.lineTo(...p)
  }
  ctx.lineWidth=1.4;ctx.strokeStyle='rgba(204,226,249,.24)';ctx.stroke()
 }
 stations.forEach((r,i)=>{
  ctx.strokeStyle=ids[i]===reverseIndex?'#ffffff':'rgba(233,243,251,.42)'
  ctx.lineWidth=ids[i]===reverseIndex?5:1.3
  ctx.beginPath()
  for(let q=0;q<=144;q++){
   const th=q*Math.PI/72
   const p=screen(r,5*Math.cos(th),5*Math.sin(th))
   if(!q)ctx.moveTo(...p);else ctx.lineTo(...p)
  }
  ctx.stroke()
 })
 const r=stations[0],p=screen(r,0,0)
 const [dx,dy]=[h*r[3]+g*r[4],a*(g*r[3]-h*r[4])]
 const m=Math.hypot(dx,dy),ux=dx/m,uy=dy/m
 const d=5*scale*Math.sqrt(Math.max(0,1-m*m))+10
 arrow(ctx,p[0]-(d+45)*ux,p[1]-(d+45)*uy,p[0]-d*ux,p[1]-d*uy,'white',6)
 ctx.restore()
 $('reverseHeading').textContent=group.k+'   ·   '+fmt(stations[0][0],1)+' – '+fmt(stations.at(-1)[0],1)+' mm'
}
function drawReverse(){
 const group=D.planes[reversePassage],stations=group.stations
 reverseIndex=clamp(reverseIndex,0,stations.length-1)
 const r=stations[reverseIndex]
 const off=group.offset+reverseIndex*D.per
 const s=$('reverseSlider');s.max=stations.length-1;s.value=reverseIndex
 $('reversePrev').disabled=reverseIndex===0;$('reverseNext').disabled=reverseIndex===stations.length-1
 list('#reverseBranch button').forEach((button,k)=>button.setAttribute('aria-pressed',reversePassage===k&&group.peak===reverseIndex))
 $('mapPlan').setAttribute('aria-pressed',!stackShown)
 $('mapStack').setAttribute('aria-pressed',stackShown)
 $('reverseScale').hidden=stackShown;$('reverseKey').hidden=!stackShown
 $('reverseAt').textContent=group.k+'  ·  '+fmt(r[0],2)+' mm'
 $('reverseTitle').textContent=group.k+'  ·  Plane '+(reverseIndex+1)+' of '+stations.length
 $('reverseLocation').textContent='Centre ('+fmt(r[1],2)+', '+fmt(r[2],2)+', −7.50) mm. The sign follows the local centreline.'
 $('reverseRead').textContent='Select a mesh face to read its velocity'
 $('reverseHeading').textContent='Reverse mass fraction'
 if(stackShown)drawStack();else drawBeta()
 const pts=through(get('disc'),(n,z)=>[340+60*n,340-60*z])
 const u=get('normal'),pick=paint(mapDisc,pts,u,'normal',null,off)
 reverseHit=ev=>{
  const i=pick(...xy(mapDisc,ev))
  $('reverseRead').textContent=i<0?'Select a mesh face to read its velocity':
    info(u[off+i],'normal')+(u[off+i]<0?'  ·  upstream':u[off+i]>0?'  ·  downstream':'  ·  zero flux')
 }
 const ctx=mapDisc.getContext('2d')
 ctx.fillStyle='#f1f1f1';ctx.font='29px "Times New Roman", Times, serif';ctx.textAlign='center'
 ctx.fillText('+z',340,25);ctx.fillText('+n',658,349);ctx.fillText('−n',22,349)
 const beta=100*r[6]/r[5]
 values('reverseStats',[['Reverse / net',fmt(beta,3)+'%'],['Upstream area',fmt(r[7],2)+'%'],
  ['Upstream flow',fmt(r[6]*1e6,2)+' mg/s'],['Lowest velocity',fmt(extrema(u,off,D.per)[0],4)+' m/s']])
}
function setupReverse(){
 document.querySelector('#reverseLegend .chip').style.background=cssRamp(D.signColours.map(v=>'rgb('+v.join(',')+')'))
 document.querySelector('#reverseScale div').style.background=cssRamp(blueKeys)
 list('#reverseBranch button').forEach((b,j)=>b.onclick=()=>{reversePassage=j;reverseIndex=D.planes[j].peak;drawReverse()})
 $('reverseSlider').oninput=e=>{reverseIndex=+e.target.value;drawReverse()}
 $('reversePrev').onclick=()=>{reverseIndex--;drawReverse()}
 $('reverseNext').onclick=()=>{reverseIndex++;drawReverse()}
 $('mapPlan').onclick=()=>{stackShown=false;drawReverse()}
 $('mapStack').onclick=()=>{stackShown=true;drawReverse()}
 mapDisc.onpointermove=mapDisc.onclick=e=>reverseHit(e)
 mapView.onkeydown=e=>{
  if(['ArrowLeft','ArrowRight'].includes(e.key)){
   e.preventDefault();reverseIndex+=e.key==='ArrowLeft'?-1:1;drawReverse()
  }
 }
 mapView.onclick=e=>{reversePick(...xy(mapView,e));drawReverse()}
 drawReverse()
}
