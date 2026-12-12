// Sweep the published quadrilaterals on the actual grid stations. The index of
// each 3-D element matches the ordering of [t, metal] in the archive.
function plateMesh(D,prisms){
 const {uv,quads,cap,levels,terminals,counts}=D.plate
 const n=uv.length,nz=levels.length,nf=D.per,nc=quads.length-nf
 const lines=D.planes.map((group,j)=>[terminals[j][0],...group.stations,terminals[j][1]])
 const blocks=lines.reduce((s,v)=>s+v.length,0)
 const total=counts.reduce((s,t)=>s+t,0),firstWedge=D.liquid+counts[3],firstCap=firstWedge+counts[4]
 const vertices=blocks*n+prisms.length/2*nz+cap[0].length*cap[1].length*2
 const nodes=new Float64Array(3*vertices)
 const conn=new Uint32Array(total*8)
 let next=0,f=0,g=D.liquid
 for(const line of lines){
  for(let s=0;s<line.length;s++){
   const [,x,y,tx,ty]=line[s]
   for(let j=0;j<n;j++){
    const p=(next+j)*3
    nodes[p]=x-ty*uv[j][0];nodes[p+1]=y+tx*uv[j][0];nodes[p+2]=uv[j][1]-7.5
   }
   if(s+1<line.length)for(let j=0;j<nf+nc;j++){
    const off=8*(j<nf?f++:g++)
    for(let k=0;k<4;k++){
     conn[off+k]=next+quads[j][k]
     conn[off+k+4]=next+n+quads[j][k]
    }
   }
   next+=n
  }
 }
 if(f!==D.liquid||g!==firstWedge)throw Error('Discontinuous tube mesh')
 for(let j=0;j<prisms.length;j+=6){
  for(let k=0;k<3;k++)for(let z=0;z<nz;z++){
   const p=(next+nz*k+z)*3
   nodes[p]=prisms[j+k*2];nodes[p+1]=prisms[j+k*2+1];nodes[p+2]=levels[z]
  }
  for(let z=0;z<nz-1;z++){
   const off=8*g++
   for(let k=0;k<3;k++){
    conn[off+k]=next+nz*k+z
    conn[off+k+3]=next+nz*k+z+1
   }
  }
  next+=3*nz
 }
 if(g!==firstCap)throw Error('Discontinuous plate mesh')
 const nx=cap[0].length,ny=cap[1].length
 for(const z of cap[2])for(const y of cap[1])for(const x of cap[0]){
  const p=next++*3
  nodes[p]=x;nodes[p+1]=y;nodes[p+2]=z
 }
 for(let j=0;j<ny-1;j++)for(let i=0;i<nx-1;i++){
  const q=vertices-2*nx*ny+j*nx+i,off=g++*8
  conn[off]=q;conn[off+1]=q+1;conn[off+2]=q+nx+1;conn[off+3]=q+nx
  for(let k=0;k<4;k++)conn[off+k+4]=conn[off+k]+nx*ny
 }
 if(next!==vertices||total!==g)throw Error('Invalid cap dimensions')
 return {nodes,conn,total,firstWedge,firstCap,liquid:D.liquid}
}

// Intersect all edges of each convex cell with a coordinate plane. A plane
// on a shared face takes the trace from the positive-coordinate side. No
// averaging crosses a fluid-solid interface or a nonconformal plate joint.
function plateCut(mesh,axis,value,temperatures){
 const {nodes,conn,total,firstWedge,firstCap,liquid}=mesh
 const side=new Uint8Array(nodes.length/3)
 for(let i=0,j=axis;i<side.length;i++,j+=3)side[i]=nodes[j]>value+1e-10
 const edgeH=[0,1,1,2,2,3,3,0,4,5,5,6,6,7,7,4,0,4,1,5,2,6,3,7]
 const edgeP=[0,1,1,2,2,0,3,4,4,5,5,3,0,3,1,4,2,5]
 const aa=axis===0?1:0,bb=axis===2?1:2
 const xy=[],ids=[],cells=[],areas=[]
 const stats=['Liquid','Aluminium'].map(name=>({name,area:0,sum:0,min:Infinity,max:-Infinity,count:0}))
 const u=new Float64Array(12),v=new Float64Array(12),angles=new Float64Array(12)
 const order=new Int32Array(12)
 for(let cell=0,o=0;cell<total;cell++,o+=8){
  const wedge=cell>=firstWedge&&cell<firstCap
  const m=wedge?6:8,ref=side[conn[o]]
  let k=1
  while(k<m&&ref===side[conn[o+k]])k++
  if(k===m)continue
  const edges=wedge?edgeP:edgeH
  let count=0,cx=0,cy=0
  for(let e=0;e<edges.length;e+=2){
   const i=conn[o+edges[e]],j=conn[o+edges[e+1]]
   if(side[i]===side[j])continue
   const a=i*3,b=j*3
   const t=Math.max(0,Math.min(1,(value-nodes[a+axis])/(nodes[b+axis]-nodes[a+axis])))
   const x=nodes[a+aa]+t*(nodes[b+aa]-nodes[a+aa])
   const y=nodes[a+bb]+t*(nodes[b+bb]-nodes[a+bb])
   let p=0
   while(p<count&&(Math.abs(u[p]-x)>1e-10||Math.abs(v[p]-y)>1e-10))p++
   if(p!==count)continue
   u[count]=x;v[count]=y;cx+=x;cy+=y
   count++
  }
  if(count<3)continue
  cx/=count;cy/=count
  for(let j=0;j<count;j++){
   angles[j]=Math.atan2(v[j]-cy,u[j]-cx)
   let h=j
   while(h>0&&angles[order[h-1]]>angles[j]){order[h]=order[h-1];h--}
   order[h]=j
  }
  let area=0
  for(let j=0;j<count;j++){
   const i=order[j],k=order[(j+1)%count]
   area+=.5*((u[i]-cx)*(v[k]-cy)-(u[k]-cx)*(v[i]-cy))
  }
  if(area<1.e-12)continue
  const q=stats[cell<liquid?0:1]
  const t=temperatures[cell]+293.15
  q.area+=area;q.sum+=area*t;q.min=Math.min(q.min,t);q.max=Math.max(q.max,t);q.count++
  cells.push(cell);areas.push(area)
  // The existing atlas rasteriser draws pairs of triangles per quad.
  for(let j=1;j+1<count;j+=2){
   ids.push(cell)
   for(let face=0;face<4;face++){
    const p=order[face===0?0:Math.min(count-1,j+face-1)]
    xy.push(u[p],v[p])
   }
  }
 }
 const area=[158*15,366*15,366*158][axis],error=Math.abs(stats[0].area+stats[1].area-area)
 if(error>1e-6)throw Error('Section area discrepancy of '+error+' square mm')
 for(const q of stats){
  if(q.area>0)q.mean=q.sum/q.area
  else q.min=q.max=q.mean=null
 }
 return {points:Float64Array.from(xy),ids:Uint32Array.from(ids),cells,areas,stats,axis,value,error}
}
if(typeof module!=='undefined'&&module.exports)module.exports={plateMesh,plateCut}
