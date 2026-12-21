"""Print the mixed monomials of the odd covariance coefficient."""
from pair import *
def extraction():
    a,d,c=directions('A')
    z={}
    for k,l in [(a,a),(c,c),(d,d),(a,c),(a,d)]:
        p=terms('A',k,l,1);n=terms('A',k,l,-1)
        rows=[]
        for (H,r),v in p.items():
            value=(v-n[H,r])/2
            if not value:continue
            rows.append(dict(words=H,rate=str(r),weight=str(value),decimal=fmt(value)))
        z[str((k,l))]=rows
    assert not z[str((a,a))] and not z[str((c,c))]
    v=z[str((d,d))]
    assert len(v)==2 and v[0]['rate']==v[1]['rate'] and F(v[0]['weight'])==-F(v[1]['weight'])
    w=z[str((a,c))]
    assert len(w)==3 and any(z['words']==((neg(d),),(neg(d),))for z in w)
    return json.loads(json.dumps(z))
if __name__=='__main__':
    output=extraction();filepath=here/'selection.json'
    if '--write'in sys.argv:
        with filepath.open('x',encoding='ascii')as f:json.dump(output,f,indent=2);f.write('\n')
    else:assert output==json.loads(filepath.read_bytes())
    for k,r in output.items():print(k,[(i['rate'],i['decimal'])for i in r])
