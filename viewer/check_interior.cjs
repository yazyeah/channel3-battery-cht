'use strict'
const assert=require('node:assert/strict')
const fs=require('node:fs')
const path=require('node:path')
const root=path.resolve(__dirname,'..')
const {exposedCells}=require('./internal.js')
const grid=require(path.join(root,'work/atlas/interior_axes.json'))
const field=fs.readFileSync(path.join(root,'work/atlas/interior_field.f64'))
const t=new Float64Array(field.buffer,field.byteOffset,field.byteLength/8)
const expected=require(path.join(root,'results/verification/interior_ui.json'))
const metrics=['count','faces','mean','maximum','minimum','volume','fraction','skinArea']
const largest=Object.fromEntries(metrics.map(key=>[key,0]))
let cases=0,faces=0
for(const [mode,records] of Object.entries(expected)){
 for(const rec of records){
  const r=exposedCells(grid,293.15,t,mode,rec.parameter)
  assert.equal(r.points.length,r.faces*12)
  assert.equal(r.index.length,r.faces)
  for(const key of metrics){
   const err=Math.abs(r[key]-rec[key])
   largest[key]=Math.max(largest[key],err)
   if(['count','faces'].includes(key))assert.equal(r[key],rec[key])
   else assert.ok(err<Math.max(1.e-8,Math.abs(rec[key])*1e-8),[mode,rec.parameter,key,r[key],rec[key],err].join(' '))
  }
  // Every generated face must be made up of four true corners of its owner.
  const distinct=new Set()
  for(let i=0;i<r.faces;i++){
   const j=r.index[i]
   if(mode==='threshold')assert.ok(t[j]+293.15>rec.parameter)
   const owner=[j%72,Math.floor(j/72)%34,Math.floor(j/2448)]
   let fixed=0,uid=0
   for(let k=0;k<3;k++){
    const lo=grid[k][owner[k]],hi=grid[k][owner[k]+1]
    let hits=0
    for(let h=0;h<4;h++){
     const value=r.points[i*12+h*3+k]
     assert.ok(value===lo||value===hi)
     hits+=+(value===hi)
    }
    if(hits!==2){assert.ok(hits===0||hits===4);fixed++;uid=j*6+k*2+(hits===4?1:0)}
   }
   assert.equal(fixed,1)
   assert.ok(!distinct.has(uid))
   distinct.add(uid)
  }
  cases++;faces+=r.faces
 }
}
const report={cases,faces,largest}
fs.writeFileSync(path.join(root,'results/verification/interior_geometry.json'),JSON.stringify(report,null,2))
console.log(report)
