"""Run a bounded list of calculations serially on one local student licence."""
from run import launch, ROOT
import json,sys,time
from pathlib import Path

def process(plan):
    for item in plan:
        k=item['job']
        wd=ROOT/'work'/k
        if (wd/'done.json').exists() and json.loads((wd/'done.json').read_text())['ok']:
            raise FileExistsError('Previously solved directory '+k)
        for attempt in range(2):
            try:
                launch(**item)
                break
            except RuntimeError:
                log=(wd/'process.log').read_text(errors='replace')
                if attempt==0 and 'Unexpected license problem' in log:
                    time.sleep(25)
                    continue
                raise
        if item['worker']=='solve':
            rr=json.loads((wd/'residual_history.json').read_text())
            m=json.loads((wd/'metrics.json').read_text())
            chk=rr[-1]
            print('AUDIT',k,chk,'Q imbalance',m['heat']['Net'],'mass imbalance',m['mass']['Net'],flush=True)
            if abs(m['heat']['Net'])>.08 or abs(m['mass']['Net'])>3e-7 or max(chk[1:])>3e-5:
                raise RuntimeError('Review convergence in '+k)
        time.sleep(4)

if __name__=='__main__':
    process(json.loads(Path(sys.argv[1]).read_text(encoding='utf-8-sig')))
