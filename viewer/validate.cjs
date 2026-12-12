'use strict'
const fs=require('node:fs')
const path=require('node:path')
const {solveLayout}=require('./conduction.js')
const sets=require('./layouts.json')
const out=path.join(__dirname,'..','work','atlas')
fs.mkdirSync(out,{recursive:true})
const f=fs.openSync(path.join(out,'client-fields.f64'),'w')
let peakDiff=0,scalars=0,models=0
try{
 for(const batch of sets)for(const config of batch.choices){
  const r=solveLayout(config.gaps,batch.mm)
  for(const k of ['peak','mean','spread','Qbase','ext']){
   const err=Math.abs(config[k]-r[k])
   if(!(err<1e-7))throw Error(k+' '+err+' for '+config.gaps.join('-'))
   peakDiff=Math.max(peakDiff,err)
   scalars++
  }
  const expected=batch.budget*.001*.148*.115*2698
  if(Math.abs(r.mass-expected)>1e-10)throw Error('mass mismatch')
  fs.writeSync(f,Buffer.from(r.T.buffer))
  models++
 }
}finally{fs.closeSync(f)}
console.log('Browser solver',models,'models',scalars,'scalar differences, maximum',peakDiff)
