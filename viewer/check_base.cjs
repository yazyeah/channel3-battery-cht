'use strict'
const fs=require('node:fs')
const path=require('node:path')
const assert=require('node:assert/strict')
const {makeConductor}=require('./base_solver.js')
const d=require('./base.json')
const work=path.resolve(__dirname,'../work/atlas')
fs.mkdirSync(work,{recursive:true})
const dir=fs.openSync(path.join(work,'base_cases.f64'),'w')
const model=makeConductor(d)
let n=0
function record(b){
 const out=model.solve(b)
 assert.equal(out.length,107712)
 assert.ok(out.every(v=>v>293.15&&v<385))
 assert.equal(fs.writeSync(dir,Buffer.from(out.buffer)),out.byteLength)
 n++
}
try{
 record(model.boundary)
 for(const f of [25,50,75,100])record(model.prescribe('even',f))
 for(const T of [293.15,295.65,298.15,300])record(model.prescribe('uniform',T))
 for(const q of [.5,1])for(let j=1;j<=12;j++)record(model.prescribe('foot',q,j))
 assert.equal(n,33)
 console.log('Prescribed bases',n,'interior temperatures',n*107712)
}finally{
 fs.closeSync(dir)
}
