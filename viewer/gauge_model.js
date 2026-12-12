// Integer ticks encode one of nine available gauges per sheet.
const alternating=[1,3,5,7,9,11]
function gaugeSteps(code){
 const result=[]
 for(let j=0;j<6;j++){result.push(code%9);code=Math.floor(code/9)}
 if(code!==0||result.reduce((s,q)=>s+q,0)!==24)throw Error('Invalid gauge choice.')
 return result
}
function gaugeCode(steps){
 if(steps.some(v=>v<0||v>8)||steps.reduce((s,x)=>s+x,0)!==24)throw Error('Mass constraint violated.')
 return steps.reduce((s,x,j)=>s+x*9**j,0)
}
function gaugeResult(info,cloud,index,solve){
 const steps=gaugeSteps(cloud[6*index])
 const widths=steps.map(v=>info.nominal*(16+v)/20)
 const record=solve(alternating,widths,info.boundary)
 const diff=['peak','spread','mean','Qbase','ext'].map((k,i)=>Math.abs(record[k]-cloud[6*index+i+1]))
 if(!diff.every(x=>x<1e-7))throw Error('Stored and computed thermal responses differ.')
 const expected=info.total_mm*.001*.148*.115*2698
 if(Math.abs(record.mass-expected)>1e-10)throw Error('Changed aluminium mass.')
 return {record,widths,steps,diff}
}
if(typeof module!=='undefined'&&module.exports)module.exports={gaugeResult,gaugeCode,gaugeSteps}
