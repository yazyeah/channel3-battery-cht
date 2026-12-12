const sampleApp=(()=>{
 let decks,deck,width,best,point,canvas,handlerInstalled=false
 const K=t=>fmt(t,3)+' K'
 const axes=()=>[deck.u[0],deck.u.at(-1),deck.v[0],deck.v.at(-1)]
 const coords=p=>deck.a+' = '+fmt(p.u,1)+', '+deck.b+' = '+fmt(p.v,1)+'\u00a0mm'
 function draw(){
  const [x0,x1,y0,y1]=axes()
  const nx=x1-x0,ny=y1-y0
  const s=6,W=canvas.width=s*nx,H=canvas.height=s*ny
  // Use the physical extents for both axes, including the nonuniform z spacing.
  const X=u=>Math.round(s*(u-x0)),Y=v=>Math.round(s*(y1-v))
  const ctx=canvas.getContext('2d')
  const limits=$('sampleLocal').checked?[deck.min,deck.max]:[290,390]
  const [lo,hi]=limits
  const pal=D.palettes.heat
  for(let j=0;j<deck.H;j++)for(let k=0;k<deck.W;k++){
   const n=clamp(Math.round((deck.T[j][k]-lo)/(hi-lo)*255),0,255)
   ctx.fillStyle='rgb('+pal[n].join(',')+')'
   ctx.fillRect(X(deck.u[k]),Y(deck.v[j+1]),X(deck.u[k+1])-X(deck.u[k]),Y(deck.v[j])-Y(deck.v[j+1]))
  }
  for(const [colour,weight] of [['#000',7],['#fff',3]]){
   ctx.lineWidth=weight;ctx.strokeStyle=colour
   ctx.strokeRect((point.u-x0-width/2)*s,(y1-point.v-width/2)*s,s*width,s*width)
  }
  legend('sampleLegend','exterior',limits)
  $('samplePosition').textContent=coords(point)
  $('sampleLengthLabel').textContent=width+' mm'
  $('samplingExtent').textContent=nx+' × '+ny+' mm'
  $('sampleAxes').textContent=deck.a+' →  ·  '+deck.b+' ↑'
  $('sampleHint').textContent='Best mean  '+K(best.value)+' at '+coords(best)+'.'
  values('sampleValues',[
    ['Internal peak',K(M.t_peak)],['Surface maximum',K(deck.max)],['Square mean',K(point.value)],
    ['Deficit from peak',K(M.t_peak-point.value)],['Below best position',K(Math.max(0,best.value-point.value))]])
  for(const button of list('#sampleSizes button'))button.setAttribute('aria-pressed',Number(button.dataset.mm)===width)
  canvas.setAttribute('aria-description','Square at '+coords(point)+', mean '+K(point.value))
 }
 function move(u,v){point=PatchField.mean(deck,u,v,width);draw()}
 function update(atBest){
  deck=decks[$('sampleSide').selectedIndex]
  width=Number($('sampleLength').value)
  best=PatchField.best(deck,width)
  if(atBest||!point)point=best
  else point=PatchField.mean(deck,point.u,point.v,width)
  draw()
 }
 function pick(e){
  const [x0,x1,y0,y1]=axes()
  const r=canvas.getBoundingClientRect()
  move(x0+(e.clientX-r.left)/r.width*(x1-x0),y1-(e.clientY-r.top)/r.height*(y1-y0))
 }
 function wire(){
  $('sampleLength').oninput=()=>update(false)
  $('sampleSide').onchange=()=>update(true)
  $('sampleLocal').onchange=draw
  $('sampleBest').onclick=()=>update(true)
  for(const button of list('#sampleSizes button'))button.onclick=()=>{
    $('sampleLength').value=button.dataset.mm;update(true)
  }
  canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);pick(e)}
  canvas.onpointermove=e=>{if(canvas.hasPointerCapture(e.pointerId))pick(e)}
  canvas.onkeydown=e=>{
   const moves={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,1],ArrowDown:[0,-1]}
   if(!(e.key in moves))return
   e.preventDefault()
   const [u,v]=moves[e.key],m=e.shiftKey?5:1
   move(point.u+m*u,point.v+m*v)
  }
 }
 return {
  show(){
   if(!handlerInstalled){
    canvas=$('samplePlot')
    decks=PatchField.build(get('outer'),get('exterior'))
    handlerInstalled=true;wire();update(true)
   }else draw()
  },
  current(){return {best,point,side:$('sampleSide').selectedIndex,faces:deck.W*deck.H}}
 }
})()
