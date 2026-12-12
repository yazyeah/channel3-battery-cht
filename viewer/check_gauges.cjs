'use strict'
const fs=require('node:fs'),path=require('node:path'),zlib=require('node:zlib')
const assert=require('node:assert/strict')
const crypto=require('node:crypto')
const {solveLayout}=require('./conduction.js')
const {gaugeResult,gaugeCode}=require('./gauge_model.js')
const argv=process.argv.slice(2),inProject=argv.includes('--input')
const root=path.join(__dirname,'..')
const digest=data=>crypto.createHash('sha256').update(data).digest('hex')
const read=name=>fs.readFileSync(path.join(root,name))
function check(meta,raw){
 const cloud=new Float64Array(raw.buffer.slice(raw.byteOffset,raw.byteOffset+raw.byteLength))
 const count=meta.count
 assert.equal(count,32661);assert.equal(cloud.length,6*count)
 let maxErr=0,minimum=Infinity,maximum=-Infinity,total=0,records=0
 const checkpoint=Object.values(meta.targets)
 const cases=argv.includes('--all')?Array.from({length:count},(_,i)=>i):
    Array.from(new Set([...meta.active,...checkpoint,count-1,Math.floor(count/2)]))
 const seen=new Set(),front=[]
 let low=Infinity,prior=0
 for(let i=0;i<count;i++){
  const ix=6*i
  assert.ok(cloud[ix+1]>=prior-1e-7)
  prior=cloud[ix+1]
  if(cloud[ix+2]<low){low=cloud[ix+2];front.push(i)}
  seen.add(cloud[ix])
 }
 assert.equal(seen.size,count)
 assert.deepEqual(front,meta.active)
 for(const index of cases){
  const {record,widths,steps,diff}=gaugeResult(meta,cloud,index,solveLayout)
  assert.equal(gaugeCode(steps),cloud[6*index])
  maxErr=Math.max(maxErr,...diff)
  assert.equal(record.T.length,102*48)
  for(const x of record.T){minimum=Math.min(minimum,x);maximum=Math.max(maximum,x)}
  assert.ok(minimum>=meta.tRange[0]&&maximum<=meta.tRange[1])
  total+=record.T.length
  records++
  if(records%5000===0)console.log(meta.total_mm,records,'configurations tested, max difference',maxErr)
  if(inProject&&checkpoint.includes(index)){
   const key=Object.keys(meta.targets).find(k=>meta.targets[k]===index)
   const selection=JSON.parse(read('results/screen/tailored'+meta.nominal+'/'+key+'_map.json'))
   let delta=0
   for(let j=0;j<102;j++)for(let k=0;k<48;k++)
     delta=Math.max(delta,Math.abs(record.T[48*j+k]-selection.temperatures[k][j]))
   assert.ok(delta<1e-7)
   console.log(key,widths,record.peak,record.spread,'max field error',delta)
  }
 }
 const info={nominal:meta.nominal,records,unknowns:total,minimum,maximum,maxErr,
             data:digest(raw),solver:digest(read('viewer/conduction.js')),interface:digest(read('viewer/gauge_model.js'))}
 console.log(info)
 if(inProject&&records===count)fs.writeFileSync(path.join(root,'results/screen/tailored'+meta.nominal+'/client.json'),JSON.stringify(info,null,2))
}
if(inProject){
 const mm=+argv[argv.indexOf('--input')+1]
 const base='results/screen/tailored'+mm
 check(JSON.parse(read(base+'/chart.json')),read(base+'/chart.bin'))
}else{
 const html=read('docs/index.html').toString()
 const d=JSON.parse(html.split('id="dataset">')[1].split('</script>')[0])
 for(const item of d.gauges){
   const data=d.external[item.field],raw=zlib.gunzipSync(read('docs/'+data.url))
   assert.equal(digest(raw),data.sha256)
   check(item,raw)
 }
}
