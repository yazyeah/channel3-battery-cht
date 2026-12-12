'use strict'
// Boundary of a subset of the measured control volumes. Temperatures are the
// original centre values on a rectilinear grid. The faces never interpolate them.
function exposedCells(axes,offset,temperature,mode,parameter){
 const [X,Y,Z]=axes
 const nx=X.length-1,ny=Y.length-1,nz=Z.length-1,xy=nx*ny
 const ids=temperature.length
 const active=new Uint8Array(ids)
 if(ids!==xy*nz||nx!==72||ny!==34||nz!==44)throw Error('Unsupported cell grid.')
 let min=Infinity,max=-Infinity,total=0,weight=0,volume=0,count=0,faces=0
 for(let k=0;k<nz;k++){
  const dz=Z[k+1]-Z[k]
  for(let j=0;j<ny;j++){
   const da=dz*(Y[j+1]-Y[j])
   for(let i=0;i<nx;i++){
    const p=i+nx*j+xy*k,vol=da*(X[i+1]-X[i]),T=temperature[p]+offset
    total+=vol
    const keep=mode==='cutaway'?!(i>=18&&i<54&&j<17&&k>parameter):T>parameter
    if(!keep)continue
    active[p]=1;count++;weight+=vol*T;volume+=vol
    min=Math.min(min,T);max=Math.max(max,T)
    // Subtract the pairs of faces shared with previously kept neighbours.
    faces+=6
    if(i>0&&active[p-1])faces-=2
    if(j>0&&active[p-nx])faces-=2
    if(k>0&&active[p-xy])faces-=2
   }
  }
 }
 if(!count||!(volume>0&&faces>0))throw Error('The selection contains no volumes.')
 const points=new Float64Array(faces*12),index=new Uint32Array(faces),region=new Uint8Array(faces)
 let corner=0,side=0,skinArea=0
 function square(p,axis,h,a,b,c,d){
  // Cyclic coordinates give the identical two triangles for each physical face.
  for(let j=0;j<4;j++){
   points[corner+axis]=h
   points[corner+((axis+1)%3)]=(j===0||j===3)?a:b
   points[corner+((axis+2)%3)]=j<2?c:d
   corner+=3
  }
  region[side]=16*axis+Math.floor((p%nx)/6)
  index[side++]=p
  skinArea+=(b-a)*(d-c)
 }
 for(let k=0;k<nz;k++)for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){
  const p=i+j*nx+k*xy
  if(!active[p])continue
  if(i===0||!active[p-1])square(p,0,X[i],Y[j],Y[j+1],Z[k],Z[k+1])
  if(i===nx-1||!active[p+1])square(p,0,X[i+1],Y[j],Y[j+1],Z[k],Z[k+1])
  if(j===0||!active[p-nx])square(p,1,Y[j],Z[k],Z[k+1],X[i],X[i+1])
  if(j===ny-1||!active[p+nx])square(p,1,Y[j+1],Z[k],Z[k+1],X[i],X[i+1])
  if(k===0||!active[p-xy])square(p,2,Z[k],X[i],X[i+1],Y[j],Y[j+1])
  if(k===nz-1||!active[p+xy])square(p,2,Z[k+1],X[i],X[i+1],Y[j],Y[j+1])
 }
 if(side!==faces||corner!==points.length)throw Error('Invalid exposed face count.')
 return {points,index,region,temperature,offset,faces,count,mode,parameter,volume,fraction:volume/total,
         minimum:min,maximum:max,mean:weight/volume,skinArea}
}
if(typeof module==='object'&&module.exports)module.exports={exposedCells}
