function guidePage(){
 $('readingPeak').textContent=fmt(M.t_peak,2)+' K'
 $('readingFrames').textContent=D.gallery.length
 $('readingOutlets').hidden=!pages.includes('outlets')
 $('readingConditions').hidden=!pages.includes('conditions')
 $('readingWidths').hidden=!pages.includes('gauges')
 $('readingPerf').hidden=!pages.includes('performance')
 for(const anchor of list('.directory a[href^="#/original/"]')){
  const key=anchor.getAttribute('href').slice('#/original/'.length)
  if(!D.gallery.some(f=>f.key===key))throw Error('The linked Fluent field is absent: '+key)
 }
}