"""12b inputs. No torque, rpm or upstream labels exposed to prediction program."""
from seal import *
def alternate(kind):
    if kind=='sound':
        from audio_source import members
        src=sorted(Path(a.filename).stem for p,a in members())
        assert len(src)==81 and len(set(src))==81
        rows=[np.load(D/(f+'.npy')) for f in src]
        dump(P/'audio_manifest.json',{f:json.loads((D/(f+'.json')).read_text()) for f in src})
    else:
        check(LAB)
        rows=[]
        counts=[]
        with zipfile.ZipFile(LAB) as a:
            for f in cohort().values():
                if kind=='pitot':
                    h1,h2,x=mat(a,f,['HotWire1','HotWire2','Speed'])
                    counts.append((np.isnan(h1).sum(),np.isnan(h2).sum()))
                    assert counts[-1]==(120000,120000)
                else:
                    assert kind=='electric'
                    v,i=mat(a,f,['Volts','Current'])
                    x=np.stack([v,i])
                assert x.shape[-1]==120000 and np.isfinite(x).all()
                rows.append(x)
        if kind=='pitot':
            dump('missing.json',dict(n=len(rows),both_nan=len(counts),per_channel=int(np.sum(counts,axis=0)[0])))
    idx,sign=order(kind,len(rows))
    x=np.stack(rows)[idx]
    if kind!='electric':x[sign<0,60000:]=x[sign<0,-1:59999:-1]
    write(kind,x)
if __name__=='__main__':
    P.mkdir(exist_ok=True)
    alternate(sys.argv[1])
