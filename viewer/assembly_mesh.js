// Closed surfaces in millimetres, tessellated independently of the CFD grid.
function makeAssembly(spec){
 const [length,width,depth]=spec.plate,mid=-depth/2,r=spec.radius,n=spec.angular
 const [dx,dy,dz]=spec.cell
 const materials={plate:[176,193,207],cell:[129,151,172],sheet:[255,201,115],
                  A:[98,183,247],B:[111,218,193],C:[255,131,60]}
 function body(key,id){
  const xyz=[],triangles=[],normal=[],colour=materials[key]
  function vertex(point,norm){
   xyz.push(...point);normal.push(...norm)
   return xyz.length/3-1
  }
  function face(a,b,c){
   const ai=a*3,bi=b*3,ci=c*3
   const x=xyz[bi]-xyz[ai],y=xyz[bi+1]-xyz[ai+1],z=xyz[bi+2]-xyz[ai+2]
   const v=xyz[ci]-xyz[ai],w=xyz[ci+1]-xyz[ai+1],q=xyz[ci+2]-xyz[ai+2]
   const dot=(y*q-z*w)*normal[ai]+(z*v-x*q)*normal[ai+1]+(x*w-y*v)*normal[ai+2]
   if(Math.abs(dot)<1e-11)throw Error('Degenerate assembly facet')
   if(dot>0)triangles.push(a,b,c)
   else triangles.push(a,c,b)
  }
  function quad(a,b,c,d){face(a,b,c);face(a,c,d)}
  function plane(area,p,norm){
   const ids=area.xy.map(v=>vertex(p(...v),norm))
   for(const [a,b,c] of area.faces)face(ids[a],ids[b],ids[c])
  }
  function rect(axis,sign,pos,lo,hi){
   const u=(axis+1)%3,v=(axis+2)%3
   const norm=[0,0,0];norm[axis]=sign
   const ids=[]
   for(const [a,b] of [[lo,lo],[hi,lo],[hi,hi],[lo,hi]]){
    const p=[0,0,0];p[axis]=pos;p[u]=a[u];p[v]=b[v]
    ids.push(vertex(p,norm))
   }
   quad(...ids)
  }
  function finish(){
   return {key,id,colour,xyz:Float64Array.from(xyz),normal:Float64Array.from(normal),triangles:Uint32Array.from(triangles)}
  }
  return {vertex,face,quad,plane,rect,finish}
 }
 function tube(run,m,kind){
  const fluid=kind==='liquid',sign=fluid?1:-1,first=kind==='lower'?n/2:0,last=kind==='upper'?n/2:n
  const rows=[]
  for(const [x,y,u,v] of run.path){
   const row=[]
   for(let j=first;j<=last;j++){
    const t=j/n*(Math.PI*2),c=Math.cos(t),s=Math.sin(t)
    row.push(m.vertex([x+u*r*c,y+v*r*c,mid+r*s],[sign*u*c,sign*v*c,sign*s]))
   }
   if(rows.length){
    const previous=rows.at(-1)
    for(let i=1;i<row.length;i++)m.quad(previous[i-1],row[i-1],row[i],previous[i])
   }
   rows.push(row)
  }
  if(fluid)for(const side of [1,-1]){
   const norm=[0,side,0],x=run.path[0][0],y=side*width/2,center=m.vertex([x,y,mid],norm)
   let previous
   for(let i=0;i<=n;i++){
    const a=i/n*(Math.PI*2)
    const next=m.vertex([x+r*Math.cos(a),y,mid+r*Math.sin(a)],norm)
    if(i)m.face(center,previous,next)
    previous=next
   }
  }
 }
 function metal(open){
  const m=body('plate',1)
  const lo=[0,-width/2,-depth],hi=[length,width/2,open?mid:0]
  m.rect(0,-1,0,lo,hi);m.rect(0,1,length,lo,hi);m.rect(2,-1,-depth,lo,hi)
  if(!open)m.rect(2,1,0,lo,hi)
  else for(const area of spec.roof)m.plane(area,(x,y)=>[x,y,mid],[0,0,1])
  for(const side of [1,-1]){
   m.plane(spec.end,(x,z)=>[x,side*width/2,z],[0,side,0])
   if(!open)m.plane(spec.end,(x,z)=>[x,side*width/2,-depth-z],[0,side,0])
  }
  for(const run of spec.runs){
   tube(run,m,'lower')
   if(!open)tube(run,m,'upper')
  }
  return m.finish()
 }
 const fluid=spec.runs.map((run,i)=>{
  const m=body(run.name,i+2);tube(run,m,'liquid');return m.finish()
 })
 function solids(selection){
  const gaps=selection.gaps,widths=selection.widths
  const places=new Map(gaps.map((g,j)=>[g,widths[j]]))
  const margin=(length-12*dx-widths.reduce((a,b)=>a+b,0))/2
  let x=margin
  const parts=[]
  function add(material,size){
   const m=body(material,parts.length+5)
   const a=[x,-dy/2,0],b=[x+size,dy/2,dz]
   for(let k=0;k<3;k++){
    m.rect(k,-1,a[k],a,b)
    m.rect(k,1,b[k],a,b)
   }
   parts.push(m.finish());x+=size
  }
  for(let i=1;i<=12;i++){add('cell',dx);if(places.has(i))add('sheet',places.get(i))}
  if(margin<0||Math.abs(x+margin-length)>1.e-7||parts.length!==gaps.length+12)throw Error('Inconsistent assembly')
  return {parts,margin}
 }
 return {materials,fluid,open:metal(true),plate:metal(false),solids}
}
if(typeof module==='object'&&module.exports)module.exports=makeAssembly
