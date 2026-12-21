"""Price all original drift and endpoint rows. No refit of the camera."""
from install import load,here,set_static,sys,json,F
from fields import module
def prices(k):
    if k=='strong_angular/force':
        tab=load(k)
        for label,row in load('tilted/single').items():
            tab[label]['rms']=row
        return tab
    aliases={'strong_score/early':'tilted/early','strong_score/units':'shifted/units',
        'shifted/checked':'tilted/score','shifted/split_checked':'shifted/split_checked',
        'joint_forces/force_checked':'tilted/force','late_fields/checked':'tilted/direct',
        'joint_modes/checked':'tilted/terminal','late/pairs':'tilted/pairs','jac_cost/checked':'tilted_jac/checked'}
    return load(aliases.get(k,k))
def calculate():
    m=module('late/pairs')
    m.a.load=prices
    set_static(m.a.mm)
    return m.a.run()
def final():
    m=module('late/prices')
    m.load=prices
    d=m.run()
    old=load('late/prices')
    for i,row in enumerate(d['pairs']):
        for k,x in row.items():
            row[k]=m.out(min(F(x),F(old['pairs'][i][k])))
    for tag,row in d['labels'].items():
        prev=old['labels'][tag]
        assert row['center']==prev['center']
        for k in ('late','late_R','late_M','early','radius'):
            row[k]=m.out(min(F(row[k]),F(prev[k])))
    return d
if __name__=='__main__':
    assert __debug__
    print(json.dumps(calculate() if '--pairs' in sys.argv else final(),indent=1))
