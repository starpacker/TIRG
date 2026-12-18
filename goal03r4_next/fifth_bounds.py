"""Replace the terminal direction charge and same-triangle lower certificate."""
import fourth_bounds as last
from second_bounds import *
def stage():
    _,_,S,t,k,old,table=last.stage()
    raw=read(base/'fourth_bounds.json')
    assert k==F(raw['B_drive_information_upper'])
    assert F(raw['joint']['failure_union_upper'])==old
    hi=F('.000246311886274')
    assert ('dynamic upper '+fmt(hi)) in (base/'a_dynamic/multi_quote.txt').read_text('utf8').splitlines()
    d=prices()[0]
    dc=up(rr(d)-rr(F('.000262754')-hi)/(1-iv.exp(-R('1.37'))),17)
    js=up(rr(dc)*(1-iv.exp(-R('1.37')))+R('1.07')*rr(S),16)
    # Outward-rounding the intermediate dynamic cost before applying the support
    # can spend more than the 1.77e-18 slack of the direct, unsplit quote.
    assert dc<=F('.000752958775474')
    table['B']=(F('9.0156193733e-6'),F('5.4738323632e-6'),F('.48'))
    rows=[json.loads(x) for x in (base/'b_time/formal.jsonl').read_text().splitlines()]
    assert len(rows)==128 and len(set(d['sha'] for d in rows))==128
    assert iv.exp(-R('8.2'))<R('.000274654')
    return dc,js,S,t,k,old+F('.000274654'),table
def receipt():
    assert __debug__
    d,js,S,t,k,budget,table=stage()
    hi=caps(d,S,t,k)
    y=assemble(budget,hi,js,k,table)
    assert F(y['channels']['B']['I'][0])>F('2.9698166582e-5')
    return dict(status='INCONCLUSIVE',law='discrete passive startup only',
                B_drive_information_upper=fmt(k),support_upper=fmt(d),mixed_JS_upper=fmt(js),
                added_fifth_column=False,confirmation_opened=False,joint=y)
if __name__=='__main__':
    r=receipt()
    p=base/'fifth_bounds.json'
    if '--emit' in sys.argv:p.write_bytes((json.dumps(r,indent=2)+'\n').encode())
    else:assert read(p)==r
    last.display(r)
