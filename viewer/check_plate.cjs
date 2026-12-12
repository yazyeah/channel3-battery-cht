// Run with Node.js. The published atlas and the two solver archives use
// different containers. Both readers return the same lossless field arrays.
'use strict'
const fs=require('fs'),path=require('path'),zlib=require('zlib')
const crypto=require('crypto'),assert=require('node:assert/strict')
const {plateMesh,plateCut}=require('./plate_mesh.js')
const root=path.resolve(__dirname,'..')
const choice=process.argv[2]||'release'
const site=path.join(root,'docs')
const file=choice==='release'?path.join(site,'index.html'):path.join(root,'work/atlas/archive_'+choice+'.txt')
const html=fs.readFileSync(file,'utf8')
const info=JSON.parse(html.split('id="dataset">')[1].split('</script>')[0])
const dir=path.join(root,'review/plate_'+choice)
fs.mkdirSync(dir,{recursive:true})
function field(key){
 const pack=info.external?.[key]
 let data=pack?zlib.gunzipSync(fs.readFileSync(path.join(site,pack.url))):
   Buffer.from(html.split('id="arr_'+key+'">')[1].split('</script>')[0],'base64')
 if(pack)assert.equal(crypto.createHash('sha256').update(data).digest('hex'),pack.sha256)
 return new Float64Array(data.buffer.slice(data.byteOffset,data.byteOffset+data.byteLength))
}
const mesh=plateMesh(info,field('prisms'))
const t=new Float64Array(mesh.total)
t.set(field('t'));t.set(field('metal'),info.liquid)
const locations=[
 [0.2,10,20,29,40,60,110,180,183,185,250,285.25,298,300,320,323,337,343,365.8],
 [-78.8,-59,-39,-19,-7.2,0,19,39,59,68,78.8],
 [-14.95,-14,-12,-10,-8.1,-7.5,-6.9,-5,-3,-1,-.70,-.35,-.05]
]
const report=[]
if(choice!=='release'){
 for(const k of ['nodes','conn'])fs.writeFileSync(path.join(dir,k+'.bin'),Buffer.from(mesh[k].buffer))
 fs.writeFileSync(path.join(dir,'t.bin'),Buffer.from(t.buffer))
}
for(const [axis,levels] of locations.entries())for(const value of levels){
 const {cells,areas,points,ids,error,stats}=plateCut(mesh,axis,value,t)
 assert.equal(points.length,ids.length*8)
 let area=0,weighted=0
 for(let i=0;i<ids.length;i++){
  const j=i*8
  const a=.5*((points[j+4]-points[j])*(points[j+7]-points[j+3])-(points[j+5]-points[j+1])*(points[j+6]-points[j+2]))
  if(a< -1e-10)throw Error('negative projected area')
  area+=a;weighted+=a*t[ids[i]]
 }
 assert.ok(Math.abs(area-stats[0].area-stats[1].area)<1e-6)
 assert.ok(Math.abs(weighted+293.15*area-stats[0].sum-stats[1].sum)<.0001)
 report.push({axis,value,count:cells.length,error,stats})
 if(choice!=='release'){
  const pairs=new Float64Array(cells.length*2)
  for(let k=0;k<cells.length;k++){pairs[2*k]=cells[k];pairs[2*k+1]=areas[k]}
  fs.writeFileSync(path.join(dir,report.length+'.bin'),Buffer.from(pairs.buffer))
 }
}
let ref=path.join(root,'data/reference/plate_cuts.json')
if(choice==='release')assert.deepEqual(report,JSON.parse(fs.readFileSync(ref,'utf8')))
fs.writeFileSync(path.join(dir,'sections.json'),JSON.stringify(report,null,2))
console.log(mesh.total,'volumes,',report.length,'planes,',report.reduce((t,q)=>t+q.count,0),'cut cells, largest area error',Math.max(...report.map(q=>q.error)),'mm²')
