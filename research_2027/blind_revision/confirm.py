"""New confirmation only. No changes to 07. Predict before unlocking."""
import io,json,zlib,math,tempfile,shutil,subprocess,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pack_trap as p
from sources import save,digest
from blind import TESTS
from unlock import reveal

FIXED=TESTS//201
def pair(args,entries):
    r=p.one(args,entries,Path('blind/search'))
    alt=dict(r)
    alt['center']=0
    if r['center']==0:
        b=Path('blind/search',r['bit_sha']+'.bits').read_bytes()
    else:
        raw=zlib.decompress((p.ROOT/(str(r['offset'])+'.deflate')).read_bytes(),-15)
        assert digest(raw)==r['raw_sha']
        a=np.load(io.BytesIO(raw),allow_pickle=False)
        v=a[:p.N,0] if r['amp'] else a.squeeze()[:p.N]
        b=np.packbits(np.abs(v.astype(float))>.100,bitorder='little').tobytes()
    alt['bit_sha']=digest(b)
    Path('blind/zero',alt['bit_sha']+'.bits').write_bytes(b)
    return alt,r

def prepare(jobs=5):
    for s in ['zero','search']:Path('blind',s).mkdir(exist_ok=True,parents=True)
    entries=p.directory()
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        fs=[pool.submit(pair,r,entries) for r in p.specs(range(6,9))]
        rows=[]
        for i,f in enumerate(fs):
            rows.append(f.result())
            if i%5==4:print('completed',i+1,flush=True)
    seals={}
    for j,s in enumerate(['zero','search']):
        keys=[r[j] for r in rows]
        assert len({v['bit_sha'] for v in keys})==63
        k=p.ROOT/(s+'.key')
        save(k,keys)
        with tempfile.TemporaryDirectory() as td:
            tmp=Path(td)
            shutil.copyfile('blind.py',tmp/'blind.py')
            shutil.copytree(Path('blind',s),tmp/'inputs')
            subprocess.run([sys.executable,'-B','blind.py','inputs','results.json','--jobs',str(jobs)],
                           check=True,cwd=td,stdout=subprocess.PIPE)
            out=json.loads((tmp/'results.json').read_text())
        if s=='zero':
            out.update(tests=FIXED,cut=math.log(FIXED/.01))
            for v in out['results']:
                a,b=v['left'],v['right']
                v['on']=(1<<(a+b))>=100*FIXED*(a+b+1)*math.comb(a+b,a)
        pred=Path(s+'_pred.json')
        save(pred,out)
        seals[s]=dict(key_sha=digest(k.read_bytes()),prediction_sha=digest(pred.read_bytes()))
    save('confirm_seal.json',seals)
    print('sealed',seals)
def unblind():
    seals=json.loads(Path('confirm_seal.json').read_text())
    out={}
    for s in ['zero','search']:
        k=p.ROOT/(s+'.key')
        preds=Path(s+'_pred.json')
        assert seals[s]==dict(key_sha=digest(k.read_bytes()),prediction_sha=digest(preds.read_bytes()))
        keys=json.loads(k.read_bytes())
        pred=json.loads(preds.read_bytes())
        out[s]=reveal(keys,pred)
        save(s+'_outcome.json',dict(**out[s],**seals[s]))
        print(s,out[s]['summary'],flush=True)

if __name__=='__main__':
    import argparse
    q=argparse.ArgumentParser()
    q.add_argument('step',choices=['prepare','unblind'])
    q.add_argument('--jobs',type=int,default=5)
    arg=q.parse_args()
    if arg.step=='prepare':prepare(arg.jobs)
    else:unblind()
