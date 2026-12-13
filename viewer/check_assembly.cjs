const assert=require('node:assert/strict')
const spec=require('./geometry.json'),build=require('./assembly_mesh')
const sets=require('./variants.json')
const model=build(spec)
function measure(part){
 const {xyz:p,normal:n,triangles:t}=part
 let v=0
 for(let i=0;i<t.length;i+=3){
  const a=3*t[i],b=3*t[i+1],c=3*t[i+2]
  const x=p[b+1]*p[c+2]-p[b+2]*p[c+1],y=p[b+2]*p[c]-p[b]*p[c+2],z=p[b]*p[c+1]-p[b+1]*p[c]
  v+=(p[a]*x+p[a+1]*y+p[a+2]*z)/6
 }
 for(let j=0;j<n.length;j+=3)assert(Math.abs(Math.hypot(n[j],n[j+1],n[j+2])-1)<1e-8)
 return v
}
function close(a,b,tol=1e-5){assert(Math.abs(a-b)<tol,a+' vs '+b)}
const liquid=model.fluid.map(measure),expected=[638+2*Math.PI*10,644+2*Math.PI*10,644+2*Math.PI*10]
for(let i=0;i<3;i++){
 close(spec.runs[i].length,expected[i])
 const volume=expected[i]*Math.PI*25
 assert(liquid[i]>volume*.996&&liquid[i]<volume)
}
const liquidSum=liquid.reduce((a,b)=>a+b)
close(measure(model.plate)+liquidSum,366*158*15)
close(2*measure(model.open)+liquidSum,366*158*15)
for(const s of sets){
 const {parts,margin}=model.solids(s)
 close(margin,s.edges[0])
 const sizes=parts.map(measure)
 close(sizes.reduce((a,b)=>a+b),12*28*148*115+s.mass*1e9/2698)
 let k=0,gap=0
 for(let j=0;j<parts.length;j++){
  const obj=parts[j]
  if(obj.key==='cell'){close(sizes[j],28*148*115);k++}
  else{
   assert.equal(k,s.gaps[gap]);close(sizes[j],s.widths[gap++]*148*115)
  }
  const bounds=Array.from(obj.xyz).filter((_,i)=>i%3===0)
  for(const x of [Math.max(...bounds),Math.min(...bounds)])
   assert(s.edges.some(a=>Math.abs(a-x)<1e-5))
 }
 assert.equal(k,12);assert.equal(gap,s.gaps.length)
}
console.log('Assembly geometry checked',sets.length,'stack meshes. Display volumes in mm3',liquid,measure(model.plate),measure(model.open))
