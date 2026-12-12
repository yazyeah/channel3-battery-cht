// Finite, axis-aligned pixel on a piecewise-constant Fluent face field.
// Geometry comes directly from the original exterior mesh, in millimetres.
const PatchField=(()=>{
 const clip=(x,a,b)=>Math.max(a,Math.min(x,b))
 const rounded=x=>Math.round(1e8*x)/1e8
 const descriptions=[
  [1,-74,'Side','x','z'], [1,74,'Side','x','z'],
  [0,15,'End','y','z'], [0,351,'End','y','z'],[2,115,'Top','x','y']
 ]
 function build(xyz,raw){
  if(raw.length*12!==xyz.length)throw Error('Exterior geometry and scalar data differ')
  return descriptions.map(([k,d,part,a,b])=>{
   const axes=[0,1,2].filter(i=>i!==k)
   const faces=[],U=new Set(),V=new Set()
   for(let j=0;j<raw.length;j++){
    const offset=j*12
    if(Math.abs(xyz[offset+k]-d)>1e-7)continue
    let valid=true,u0=Infinity,u1=-Infinity,v0=Infinity,v1=-Infinity
    for(let r=0;r<4;r++){
     const m=offset+3*r
     const x=xyz[m+axes[0]], y=xyz[m+axes[1]]
     if(Math.abs(xyz[m+k]-d)>1e-7||xyz[m+2]<-1e-7){valid=false;break}
     u0=Math.min(u0,x);u1=Math.max(u1,x);v0=Math.min(v0,y);v1=Math.max(v1,y)
    }
    if(!valid||u0>=u1||v0>=v1)continue
    const e=[u0,u1,v0,v1].map(rounded)
    faces.push([...e,raw[j]+293.15])
    U.add(e[0]);U.add(e[1]);V.add(e[2]);V.add(e[3])
   }
   const u=[...U].sort((x,y)=>x-y),v=[...V].sort((x,y)=>x-y)
   const W=u.length-1,H=v.length-1
   if(!faces.length||faces.length!==W*H)throw Error('Incomplete cell surface')
   const T=Array.from({length:H},()=>new Float64Array(W).fill(NaN))
   for(const [x,X,y,Y,t] of faces){
    const col=u.indexOf(x),row=v.indexOf(y)
    if(u[col+1]!==X||v[row+1]!==Y||!Number.isNaN(T[row][col]))throw Error('Unexpected face overlap')
    T[row][col]=t
   }
   let max=-Infinity,min=Infinity
   for(const row of T)for(const t of row){min=Math.min(min,t);max=Math.max(max,t)}
   if(!Number.isFinite(max))throw Error('Missing surface temperature')
   return {k,d,part,a,b,u,v,W,H,T,max,min}
  })
 }
 function weights(e,c,w){
  const loc=clip(c,e[0]+w/2,e.at(-1)-w/2),pairs=[]
  for(let j=0;j<e.length-1;j++){
   const span=Math.min(e[j+1],loc+w/2)-Math.max(e[j],loc-w/2)
   if(span>0)pairs.push([j,span])
  }
  return {loc,pairs}
 }
 function mean(data,a,b,w){
  if(!(w>=1&&w<=Math.min(data.u.at(-1)-data.u[0],data.v.at(-1)-data.v[0])))throw Error('Invalid window size')
  const h=weights(data.u,a,w),v=weights(data.v,b,w)
  let sum=0
  for(const [r,y] of v.pairs)for(const [c,x] of h.pairs)sum+=data.T[r][c]*(x*y)
  return {u:h.loc,v:v.loc,value:sum/(w*w),w}
 }
 function trials(e,w){
  const sites=new Set()
  for(const t of e)for(const s of [t-w/2,t+w/2])sites.add(clip(s,e[0]+w/2,e.at(-1)-w/2))
  return [...sites].map(t=>weights(e,t,w))
 }
 function best(data,w){
  const X=trials(data.u,w),Y=trials(data.v,w)
  let value=-Infinity,win
  for(const b of Y){
   const row=new Float64Array(data.W)
   for(const [r,dy] of b.pairs)for(let c=0;c<data.W;c++)row[c]+=dy*data.T[r][c]
   for(const a of X){
    let q=0
    for(const [c,dx] of a.pairs)q+=dx*row[c]
    if(q>value){value=q;win={u:a.loc,v:b.loc}}
   }
  }
  const actual=mean(data,win.u,win.v,w)
  if(Math.abs(actual.value-value/(w*w))>1e-9)throw Error('Inconsistent square integral')
  return actual
 }
 return {build,best,mean}
})()
if(typeof module!=='undefined'&&module.exports)module.exports=PatchField
