'use strict'
// Finite volumes of an x–z slice averaged over the 148 mm width.
// A fixed base, constant material properties and symmetric side losses
// give a positive definite band matrix. Temperatures are solved relative to the base.
function solveLayout(gaps, thicknessMM, boundary=null){
 const nx=8, nz=48, length=.028, height=.115, width=.148
 const source=24000, h=5, base=296, air=300, dz=height/nz
 const kCell=14.9, kVertical=.9, kAl=225.94
 const gauges=Array.isArray(thicknessMM)?thicknessMM:gaps.map(()=>thicknessMM)
 const gaugeTotal=gauges.reduce((sum,x)=>sum+x,0)
 if(gauges.length!==gaps.length||gaugeTotal>=30||gauges.some(t=>!(t>0&&t<=5)))throw Error('Sheet thickness is outside the study.')
 if(gaps.length<6 || gaps.length>11 || new Set(gaps).size!==gaps.length ||
    !gaps.every(n=>Number.isInteger(n)&&n>=1&&n<=11))throw Error('Invalid gap selection.')
 const owner=[],dx=[],kx=[],kz=[],edges=[0]
 function column(cell,breadth){
  owner.push(cell);dx.push(breadth)
  edges.push(edges[edges.length-1]+1000*breadth)
  kx.push(cell?kCell:kAl);kz.push(cell?kVertical:kAl)
 }
 for(let i=1;i<=12;i++){
  for(let j=0;j<nx;j++)column(i,length/nx)
  if(gaps.includes(i))column(0,gauges[gaps.indexOf(i)]/1000)
 }
 // When a measured base is supplied, interpolate it at each column centre.
 // Only the spatially varying correction to the nominal 296 K enters the RHS.
 const lift=new Float64Array(owner.length)
 if(boundary){
  const start=15-gaugeTotal/2
  for(let x=0;x<lift.length;x++){
   const centre=start+(edges[x]+edges[x+1])/2
   let i=1
   while(i<boundary.length-1&&boundary[i][0]<centre)i++
   const [a,l]=boundary[i-1],[b,r]=boundary[i]
   const u=Math.max(0,Math.min(1,(centre-a)/(b-a)))
   lift[x]=l+(r-l)*u-base
  }
 }
 // Vertical index varies fastest, so the matrix has just nz superdiagonals.
 const n=owner.length*nz,stride=nz+1
 const band=new Float64Array(n*stride),rhs=new Float64Array(n),surface=new Float64Array(n)
 function edge(i,offset,g){
  band[i*stride]+=g
  band[(i+offset)*stride]+=g
  band[i*stride+offset]-=g
 }
 for(let x=0;x<owner.length;x++){
  const vertical=kz[x]*dx[x]*width/dz
  const side=2*h*dx[x]*dz
  const end=(x===0||x===owner.length-1)?width*dz/(1/h+.5*dx[x]/kx[x]):0
  const top=width*dx[x]/(1/h+.5*dz/kz[x])
  for(let z=0;z<nz;z++){
   const i=x*nz+z
   surface[i]=side+end+(z===nz-1?top:0)
   rhs[i]=surface[i]*(air-base)+(owner[x]?source*dx[x]*width*dz:0)
   if(z===0)rhs[i]+=2*vertical*lift[x]
   band[i*stride]+=surface[i]+(z===0?2*vertical:0)
   if(z+1<nz)edge(i,1,vertical)
   if(x+1<owner.length)edge(i,nz,2*width*dz/(dx[x]/kx[x]+dx[x+1]/kx[x+1]))
  }
 }
 for(let i=0;i<n;i++){
  const start=i*stride,diag=band[start],count=Math.min(nz,n-i-1)
  if(!(diag>0))throw Error('The thermal matrix is not positive definite.')
  for(let j=1;j<=count;j++){
   const value=band[start+j]
   if(!value)continue
   const f=value/diag
   rhs[i+j]-=f*rhs[i]
   const q=(i+j)*stride-j
   for(let r=j;r<=count;r++)band[q+r]-=f*band[start+r]
  }
 }
 for(let i=n-1;i>=0;i--){
  const start=i*stride,count=Math.min(nz,n-1-i)
  let u=rhs[i]
  for(let j=1;j<=count;j++)u-=band[start+j]*rhs[i+j]
  rhs[i]=u/band[start]
 }
 const means=new Float64Array(12),T=new Float64Array(n)
 let heat=0,loss=0,peak=-Infinity,minimum=Infinity,highest=0
 for(let x=0;x<owner.length;x++){
  heat+=2*width*dx[x]*kz[x]/dz*(rhs[x*nz]-lift[x])
  for(let z=0;z<nz;z++){
   const i=x*nz+z,t=rhs[i]+base
   T[i]=t
   loss+=surface[i]*(t-air)
   if(owner[x]){
    means[owner[x]-1]+=t/(nx*nz)
    if(t>peak){peak=t;highest=i}
    minimum=Math.min(minimum,t)
   }
  }
 }
 const q=source*12*length*height*width
 if(Math.abs(heat+loss-q)>1e-6)throw Error('The field failed its energy balance.')
 const mean=means.reduce((sum,t)=>sum+t,0)/12
 return {T,owner,edges,nz,means,peak,minimum,highest,spread:Math.max(...means)-Math.min(...means),
         mean,Qbase:heat,ext:loss,mass:gaugeTotal*.001*width*height*2698}
}
if(typeof module==='object'&&module.exports)module.exports={solveLayout}
