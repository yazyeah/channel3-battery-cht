// Orthographic depth buffer. No remote libraries or GPU context are required.
function paintAssembly(canvas,groups,state,quick){
 const dpr=quick?1:2,w=(state.mobile?650:1010)*dpr,h=(state.mobile?570:574)*dpr
 if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h}
 const ctx=canvas.getContext('2d',{alpha:false})
 const image=ctx.createImageData(w,h),pixels=image.data
 const zbuf=new Float32Array(w*h),objects=new Uint8Array(w*h)
 zbuf.fill(-Infinity)
 const a=state.yaw*Math.PI/180,b=state.pitch*Math.PI/180
 const ca=Math.cos(a),sa=Math.sin(a),cb=Math.cos(b),sb=Math.sin(b)
 const right=[ca,sa,0],up=[-sa*sb,ca*sb,cb],eye=[sa*cb,-ca*cb,sb]
 const dot=(x,y,z,q)=>x*q[0]+y*q[1]+z*q[2]
 let xmin=1e6,xmax=-1e6,ymin=1e6,ymax=-1e6
 const surfaces=new Array(32)
 const packet=[]
 for(const [part,lift] of groups){
  const {xyz:p,normal,triangles,colour,id,key}=part
  const values=new Float32Array(p.length*2)
  const liquid=key.length===1
  for(let j=0,k=0;j<p.length;j+=3,k+=6){
   const x=p[j]-183,y=p[j+1],z=p[j+2]+lift
   const sx=dot(x,y,z,right),sy=-dot(x,y,z,up)
   xmin=Math.min(xmin,sx);xmax=Math.max(xmax,sx)
   ymin=Math.min(ymin,sy);ymax=Math.max(ymax,sy)
   values[k]=sx;values[k+1]=sy;values[k+2]=dot(x,y,z,eye)
   const nx=normal[j],ny=normal[j+1],nz=normal[j+2]
   const l=dot(nx,ny,nz,right),t=dot(nx,ny,nz,up),f=dot(nx,ny,nz,eye)
   const diffuse=Math.max(0,-.40*l+.74*t+.54*f)
   const spec=Math.pow(Math.max(-.20*l+.42*t+.884*f,0),liquid?23:40)
   const edge=liquid?.13*Math.pow(1-Math.abs(f),3):0
   const accent=key==='sheet'?.23:0
   const bevel=key==='cell'?.17*(p[j+2]/115-.5):0
   const light=.34+.76*diffuse+.10*Math.max(f,0)+edge+bevel+accent
   const glint=spec*(liquid?100:70)
   values[k+3]=colour[0]*light+glint
   values[k+4]=colour[1]*light+glint
   values[k+5]=colour[2]*light+glint
  }
  surfaces[id]=key
  packet.push([values,triangles,id])
 }
 const map=Math.min(w*.91/(xmax-xmin),h*.895/(ymax-ymin))
 const dx=.5*(w-map*(xmin+xmax)),dy=.5*(h-map*(ymin+ymax))
 for(const [p,ix,owner] of packet){
  for(let k=0;k<p.length;k+=6){p[k]=p[k]*map+dx;p[k+1]=p[k+1]*map+dy}
  for(let i=0;i<ix.length;i+=3){
   const ia=ix[i]*6,ib=ix[i+1]*6,ic=ix[i+2]*6
   const ax=p[ia],ay=p[ia+1],bx=p[ib],by=p[ib+1],cx=p[ic],cy=p[ic+1]
   const ex=bx-ax,ey=by-ay,fx=cx-ax,fy=cy-ay
   const det=ex*fy-ey*fx
   if(det>=-.00001)continue
   const l=Math.ceil(Math.min(ax,bx,cx)),r=Math.floor(Math.max(ax,bx,cx))
   const t=Math.ceil(Math.min(ay,by,cy)),bot=Math.floor(Math.max(ay,by,cy))
   const ustep=fy/det,vstep=-ey/det
   for(let y=t;y<=bot;y++){
    let u=((l-ax)*fy-(y-ay)*fx)/det,v=((y-ay)*ex-(l-ax)*ey)/det
    for(let x=l,k=w*y+l;x<=r;x++,k++,u+=ustep,v+=vstep){
     const s=1-u-v
     if(u<-.000002||v<-.000002||s<-.000002)continue
     const z=p[ia+2]*s+p[ib+2]*u+p[ic+2]*v
     if(z<=zbuf[k])continue
     zbuf[k]=z
     objects[k]=owner
     pixels[k*4]=p[ia+3]*s+p[ib+3]*u+p[ic+3]*v
     pixels[k*4+1]=p[ia+4]*s+p[ib+4]*u+p[ic+4]*v
     pixels[k*4+2]=p[ia+5]*s+p[ib+5]*u+p[ic+5]*v
    }
   }
  }
 }
 let filled=0
 for(let k=0;k<objects.length;k++){
  const id=objects[k],j=k*4
  pixels[j+3]=255
  if(!id)continue
  filled++
  if(id>=5&&surfaces[id]==='cell'&&(objects[k-1]!==id||objects[k+1]!==id||objects[k-w]!==id||objects[k+w]!==id)){
   pixels[j]*=.22;pixels[j+1]*=.22;pixels[j+2]*=.22
  }
 }
 ctx.putImageData(image,0,0)
 // Put the axis triad in a free corner using the same basis as the solids.
 const q=dpr*(state.mobile?51:44)
 const probes=[[q,h-q],[q,q],[w-q,h-q],[w-q,q]]
 let start=probes[0],count=1e6
 for(const point of probes){
  let covered=0
  for(let y=point[1]-q;y<point[1]+q;y+=5)
   for(let x=point[0]-q;x<point[0]+q;x+=5)covered+=objects[y*w+x]?1:0
  if(covered<count){count=covered;start=point}
 }
 ctx.font='italic '+Math.round(q*.37)+'px "Times New Roman",Times,serif'
 ctx.textAlign='center';ctx.textBaseline='middle'
 if(count===0)for(let i=0;i<3;i++){
  const x=right[i],y=-up[i];if(Math.hypot(x,y)<.24)continue
  ctx.beginPath();ctx.moveTo(...start);ctx.lineTo(start[0]+x*q*.58,start[1]+y*q*.58)
  ctx.lineWidth=1.45*dpr;ctx.fillStyle=ctx.strokeStyle=['#ffb678','#aad8cc','#b2d7ff'][i]
  ctx.stroke()
  ctx.fillText('xyz'[i],start[0]+x*q*.83,start[1]+y*q*.83)
 }
 canvas.dataset.coverage=String(filled/(w*h))
}
