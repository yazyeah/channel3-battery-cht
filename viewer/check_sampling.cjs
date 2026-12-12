// Reconstruct square averages directly from the atlas quadrilaterals.
'use strict'
const fs=require('node:fs'),path=require('node:path'),zlib=require('node:zlib')
const assert=require('node:assert/strict'),crypto=require('node:crypto')
const Field=require('./patch_model.js')
const root=path.resolve(__dirname,'..'),site=path.join(root,'docs')
const source=process.argv[2]||'release'
const released=source==='release'
const html=fs.readFileSync(released?path.join(site,'index.html'):path.join(root,'work/atlas/archive_'+source+'.txt'),'utf8')
const info=JSON.parse(html.split('id="dataset">')[1].split('</script>')[0])
function array(key){
 const rec=info.external?.[key]
 const b=rec?zlib.gunzipSync(fs.readFileSync(path.join(site,rec.url))):Buffer.from(html.split('id="arr_'+key+'">')[1].split('</script>')[0],'base64')
 if(rec)assert.equal(crypto.createHash('sha256').update(b).digest('hex'),rec.sha256)
 return new Float64Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength))
}
const dir=path.join(root,released?'data':'results','thermometry')
const read=key=>fs.readFileSync(path.join(dir,key),'utf8')
const walls=JSON.parse(read(released?'faces.json':'surfaces_'+source+'.json'))
const [head,...body]=read(released?'locations.csv':'windows_'+source+'.csv').trim().split(/\r?\n/).map(row=>row.split(','))
const targets=body.map(row=>Object.fromEntries(head.map((key,i)=>[key,row[i]])))
const decks=Field.build(array('outer'),array('exterior'))
let nd=0,ng=0,err=0,xy=0
assert.equal(info.metrics.t_peak,walls.reference_peak_K)
assert.equal(decks.length,targets.length)
for(let i=0;i<decks.length;i++){
 const ref=walls.walls[i],deck=decks[i],row=targets[i]
 for(const axis of ['u','v'])assert.deepEqual(deck[axis],ref[axis])
 assert.equal(deck.k,ref.axis);assert.equal(deck.d,ref.plane)
 for(let j=0;j<deck.H;j++)for(let k=0;k<deck.W;k++){
  err=Math.max(err,Math.abs(deck.T[j][k]-ref.T[j][k]));nd++
 }
 for(const w of [12,24,40]){
  const result=Field.best(deck,w)
  err=Math.max(err,Math.abs(result.value-Number(row['T'+w+'_K'])))
  xy=Math.max(xy,Math.abs(result.u-Number(row['u'+w+'_mm'])),Math.abs(result.v-Number(row['v'+w+'_mm'])))
  ng++
 }
}
assert.equal(nd,11776);assert.ok(err<1e-8&&xy<1e-7,JSON.stringify({err,xy}))
console.log({surfaces:decks.length,faces:nd,averages:ng,max_abs_K:err,max_coord_mm:xy})
