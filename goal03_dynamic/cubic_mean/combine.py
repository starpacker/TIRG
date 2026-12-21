"""Pay the additional three-zero Wick orbits jointly with the seven former terms."""
from pathlib import Path
import sys
base0=Path(__file__).resolve().parent
sys.path.insert(0,str(base0.parent/'a_tri'))
from joint import *
def new_jets():
    expand=read('cubic_mean/extra')
    expand={tuple(tuple(x) for x in k):(F(a),F(b)) for name,k,a,b in expand['rows'] if not name}
    assert len(expand)==73
    assert all(k==S.canon(k) and k.count(S.zero)==3 and len(k) in (6,8) for k in expand)
    assert all(b-a<=F('2e-30') for a,b in expand.values())
    assert not set(expand).intersection(tags.values())
    return expand
def compute():
    add=new_jets()
    allnames=list(tags)
    extend()
    o=read('a_tri/joint')
    assert allnames==o['tags']
    controls=read('a_tri/more')['+'.join(allnames)]
    raw=assemble(allnames,controls)
    fix=F('1e-11')
    assert fix>F('1e-14')+2*len(add)*F('1e-30')*unit*764*3**7*(2+105*4**4)
    choices=read('a_tri/planes')
    labels={}
    for n in (6,8):
        part=Counter()
        for k,(a,b) in add.items():
            if len(k)==n:part[k]=unit*a
        raw.update(part)
        row=reduce_jet(groups(raw))
        ranks={i:moment(i,p,row[i,p],y) for i in range(1,11) for p,y in [choices[str(i)]]}
        # Basis terms at H=() remain included after L corrections.
        err=sum(ranks.values())+fix
        labels[n]=dict(added=len(part),center=lower(raw[()]),by_rank={i:upper(v) for i,v in ranks.items()},
                  error=upper(err),signed_lower=lower(raw[()]-err),
                  with_partial=lower(unit*F(read('signed_caps/checked')['additional']['72']['partial_lower'])+raw[()]-err))
    return dict(unit='1e-6',successive=labels,full_sign=None)
if __name__=='__main__':print(json.dumps(compute(),indent=1))
