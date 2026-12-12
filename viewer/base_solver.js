'use strict'
// Cell temperatures for a prescribed base. Horizontal eigenvectors correspond
// to the conservative diffusion operator with Robin data on both sides.
// Each vertical system is solved in the actual, non-uniform z coordinates.
function makeConductor(d){
 const {nx,ny,kz,ambient,h,z,source}=d
 const nz=z.length-1,N=nx*ny
 const px=d.x.basis,py=d.y.basis
 if(px.length!==nx*nx||py.length!==ny*ny||d.temperature.length!==N)throw Error('Unexpected grid.')
 const widths=z.slice(1).map((b,i)=>b-z[i])
 const conduct=[2*kz/widths[0]]
 for(let k=1;k<nz;k++)conduct.push(2*kz/(widths[k-1]+widths[k]))
 conduct.push(1/(1/h+.5*widths[nz-1]/kz))
 const scratch=new Float64Array(N),coeff=new Float64Array(N)
 function transform(src,out,forward){
  // Input and output both have x varying fastest.
  for(let y=0;y<ny;y++){
   for(let u=0;u<nx;u++){
    let s=0
    for(let x=0;x<nx;x++)s+=src[y*nx+x]*px[forward?x*nx+u:u*nx+x]
    scratch[y*nx+u]=s
   }
  }
  for(let v=0;v<ny;v++){
   for(let u=0;u<nx;u++){
    let s=0
    for(let y=0;y<ny;y++)s+=scratch[y*nx+u]*py[forward?y*ny+v:v*ny+y]
    out[v*nx+u]=s
   }
  }
 }
 const gain=new Float64Array(N*nz),selfHeat=new Float64Array(N*nz)
 const loads=new Float64Array(N),den=new Float64Array(nz)
 transform(new Float64Array(N).fill(source),loads,true)
 for(let p=0;p<N;p++){
  const w=d.x.eigen[p%nx]+d.y.eigen[Math.floor(p/nx)]
  for(let k=0;k<nz;k++){
   const j=k*N+p
   const a=k===0?0:conduct[k]/den[k-1]
   den[k]=widths[k]*w+conduct[k]+conduct[k+1]-a*conduct[k]
   if(!(den[k]>0))throw Error('Nonpositive vertical pivot.')
   gain[j]=k===0?conduct[0]:a*gain[j-N]
   selfHeat[j]=loads[p]*widths[k]+(k===0?0:a*selfHeat[j-N])
  }
  for(let k=nz-1;k>=0;k--){
   const j=k*N+p
   gain[j]=(gain[j]+(k===nz-1?0:conduct[k+1]*gain[j+N]))/den[k]
   selfHeat[j]=(selfHeat[j]+(k===nz-1?0:conduct[k+1]*selfHeat[j+N]))/den[k]
  }
 }
 const boundary=new Float64Array(d.temperature)
 const average=boundary.reduce((s,t)=>s+t,0)/N
 function solve(base){
  if(base.length!==N)throw Error('Wrong number of contact faces.')
  const out=new Float64Array(N*nz),block=new Float64Array(N)
  transform(base.map(t=>t-ambient),coeff,true)
  for(let k=0;k<nz;k++){
   for(let p=0;p<N;p++)block[p]=gain[k*N+p]*coeff[p]+selfHeat[k*N+p]
   transform(block,out.subarray(k*N,(k+1)*N),false)
  }
  for(let j=0;j<out.length;j++)out[j]+=ambient
  return out
 }
 function prescribe(mode,value,cell=1){
  if(mode==='uniform')return new Float64Array(N).fill(value)
  if(mode==='even')return boundary.map(t=>t*(1-value/100)+average*value/100)
  if(mode==='foot')return boundary.map((t,j)=>t-((1+Math.floor((j%nx)/6))===cell?value:0))
  throw Error('Unknown base condition.')
 }
 return {solve,prescribe,boundary,average}
}
if(typeof module!=='undefined')module.exports={makeConductor}
