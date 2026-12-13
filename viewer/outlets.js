// Read the three physical maps at a common polygon, without point interpolation.
let outletView
function showOutletMaps(){
 if(!outletView)outletView=buildOutlets()
 outletView.refresh()
}
function buildOutlets(){
 const book=D.outlets,raw=get('exitFields'),n=book.area.length
 const total=book.area.reduce((s,x)=>s+x,0)
 const options=[]
 for(let m=0;m<book.models.length;m++)
  for(let g=0;g<2;g++)
   options.push([book.models[m]+' · '+book.grids[g]+' → '+book.grids[g+1],[m,g],[m,g+1]])
 if(book.models.length===2)
  book.grids.forEach((name,g)=>options.push([name+' · Laminar → SST',[1,g],[0,g]]))
 const chooser=$('exitKind'),property=$('exitVariable')
 options.forEach(([name],i)=>chooser.appendChild(option(i,name)))
 chooser.value='1'
 let port=branch,active=-1,frame
 const centres=book.polygons.map((poly,i)=>{
  let x=0,z=0
  poly.forEach(([a,b],j)=>{
   const [c,d]=poly[(j+1)%poly.length],k=a*d-b*c
   x+=(a+c)*k;z+=(b+d)*k
  })
  return [x/(6*book.area[i]),z/(6*book.area[i])]
 })
 const paths=book.polygons.map(poly=>'M'+poly.map(([x,z])=>x+','+(-z)).join(' L')+'Z')
 const makeNode=(tag,attrs)=>{
  const n=document.createElementNS('http://www.w3.org/2000/svg',tag)
  for(const [key,val] of Object.entries(attrs))n.setAttribute(key,String(val))
  return n
 }
 const discs=[0,1,2].map(k=>{
  const svg=$('exitFace'+k)
  const faces=paths.map((d,i)=>{
   const node=makeNode('path',{d,'data-bin':i,'stroke-width':.012,'stroke-linejoin':'round'})
   svg.appendChild(node)
   return node
  })
  const hover=['#020304','#fff'].map((stroke,i)=>{
   const mark=makeNode('path',{stroke,'stroke-width':i ? .037 : .098,'stroke-linejoin':'round',fill:'none','pointer-events':'none'})
   svg.appendChild(mark)
   return mark
  })
  svg.addEventListener('pointermove',e=>{
   // A focus change can scroll a different patch beneath a stationary pointer.
   if(document.activeElement===$('exitIndex')||(!e.movementX&&!e.movementY))return
   const id=e.target.getAttribute('data-bin')
   if(id!==null&&+id!==active)probe(+id)
  })
  svg.addEventListener('click',e=>{
   const id=e.target.getAttribute('data-bin')
   if(id!==null)probe(+id)
  })
  svg.addEventListener('keydown',e=>{
   const dir={ArrowRight:[1,0],ArrowLeft:[-1,0],ArrowUp:[0,1],ArrowDown:[0,-1]}[e.key]
   if(!dir)return
   e.preventDefault()
   let target=active,dist=Infinity
   const [x,z]=centres[active]
   centres.forEach(([u,v],i)=>{
    const dx=u-x,dz=v-z,along=dx*dir[0]+dz*dir[1],across=dx*dir[1]-dz*dir[0]
    if(along<1e-5||Math.abs(across)>along*1.5)return
    const score=along+2.5*Math.abs(across)
    if(score<dist){dist=score;target=i}
   })
   probe(target)
  })
  return {svg,faces,hover}
 })
 function samples([model,grid],b,k){
  const offset=((model*3+b)*3+grid)*n*2+k
  return Array.from({length:n},(_,i)=>raw[offset+2*i])
 }
 function pair(b,k,a,c){
  const first=samples(a,b,k),second=samples(c,b,k)
  const change=second.map((value,i)=>(value-first[i])*(k===1?1000:1))
  const rms=Math.sqrt(change.reduce((v,d,i)=>v+d*d*book.area[i],0)/total)
  return {maps:[first,second,change],rms}
 }
 function probe(i){
  active=i
  const [x,z]=centres[i]
  const unit=frame.k?'K':'mm/s',du=frame.k?'mK':'mm/s'
  discs.forEach(({hover},j)=>{
   for(const node of hover)node.setAttribute('d',paths[i])
   const v=frame.map[j][i]
   $('exitV'+j).textContent=(j===2&&v>0?'+':'')+fmt(v,j===2?3:frame.k?5:3)+' '+(j===2?du:unit)
  })
  $('exitIndex').value=i+1
  $('exitProbe').textContent='x = '+fmt(x,3)+' mm  ·  z = '+fmt(z,3)+' mm  ·  '+fmt(book.area[i],4)+' mm²'
 }
 function peak(){
  const arr=frame.map[2]
  probe(arr.reduce((j,x,i)=>Math.abs(x)>Math.abs(arr[j])?i:j,0))
 }
 function refresh(){
  const k=+property.value,[,a,b]=options[+chooser.value]
  const cases=book.ports.map((_,i)=>[0,1].map(v=>pair(i,v,a,b)))
  const maps=cases[port][k].maps
  frame={k,map:maps}
  list('#exitPorts button').forEach((el,i)=>el.setAttribute('aria-pressed',i===port))
  const label=([m,g])=>book.models[m]+' · '+book.grids[g]
  $('exitLabel0').textContent=label(a)
  $('exitLabel1').textContent=label(b)
  $('exitTitle').textContent='Outlet '+book.ports[port]+'  ·  '+(k?'Static temperature':'Outward normal velocity')
  $('exitIntro').textContent='One opening, '+n+' common patches and '+fmt(book.coverage,2)+'% of the nominal bore area.'
  const common=cases.flatMap(row=>row[k].maps.slice(0,2).flat())
  const maxChange=Math.max(...cases.flatMap(row=>row[k].maps[2].map(Math.abs)))
  const left=k?Math.floor(Math.min(...common)*10)/10:0
  const right=k?Math.ceil(Math.max(...common)*10)/10:Math.ceil(Math.max(...common)/10)*10
  const step=k?25:5
  const limit=a[0]===0&&b[0]===0?(k?350:25):Math.ceil(maxChange/step)*step
  if(maxChange>limit||left>=right||limit<=0)throw Error('Invalid outlet map limits')
  const palette=k?'wall':'heat'
  F.exitQ=[k?'Static temperature':'Normal velocity',k?'K':'mm/s',left,right,3,palette,0]
  F.exitD=['Change',k?'mK':'mm/s',-limit,limit,3,'sign',0]
  legend('exitShared','exitQ')
  legend('exitChange','exitD')
  discs.forEach(({svg,faces},j)=>{
   const lo=j===2?-limit:left,hi=j===2?limit:right
   const colours=D.palettes[j===2?'sign':palette]
   svg.setAttribute('aria-label',$('exitLabel'+j).textContent+', outlet '+book.ports[port]+'. Use the arrow keys to step between patches.')
   faces.forEach((el,i)=>{
    const scalar=(maps[j][i]-lo)/(hi-lo)
    if(!(scalar>=0&&scalar<=1))throw Error('Outlet value outside scale')
    const fill='rgb('+colours[Math.min(255,Math.floor(256*scalar))].join(',')+')'
    el.setAttribute('fill',fill)
    el.setAttribute('stroke',fill)
   })
  })
  $('exitRows').innerHTML=cases.map(([u,t],i)=>'<tr'+(i===port?' class="chosen"':'')+'><th scope="row">'+book.ports[i]+'</th><td>'+fmt(u.rms,3)+'</td><td>'+fmt(t.rms,2)+'</td></tr>').join('')
  $('exitNote').textContent='Viewed from negative y, with x to the right and z upwards. The coordinates give the centre of the marked patch relative to the outlet centre. The first two maps share a scale. The third subtracts the first value from the second.'
  $('exitMethod').textContent='The three meshes have '+book.counts.slice(0,2).join(', ')+' and '+book.counts[2]+' faces per outlet. The overlap of those openings spans '+fmt(total,3)+' mm². Values are area averages over these patches. RMS differences use the same areas as weights.'
  if(active<0)peak()
  else probe(active)
 }
 list('#exitPorts button').forEach((el,i)=>el.onclick=()=>{port=i;refresh()})
 $('exitIndex').max=n
 $('exitIndex').onkeydown=e=>{
  if(e.key==='Enter'){e.preventDefault();e.target.blur()}
 }
 $('exitIndex').onchange=e=>{
  const i=e.target.valueAsNumber-1
  probe(Number.isInteger(i)&&i>=0&&i<n?i:active)
 }
 property.onchange=chooser.onchange=refresh
 $('exitPeak').onclick=peak
 return {refresh,probe,peak}
}
