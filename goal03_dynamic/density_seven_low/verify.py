"""Read-only verification. --work accepts existing out7 and ans7_7 streams."""
from audit import *
def check():
    out=rows()
    rec=read('density_seven_low/audit')
    targets=rec['targets']
    assert rec['scale']==grid and rec['independent_scale']==grid*10**18
    assert set(targets)=={H.hex()for H in selected(out)}
    for k,v in targets.items():
        l,h=out[bytes.fromhex(k)]
        a,b=v['independent']
        assert v['native']==[l,h] and l*10**18<=a<=b<=h*10**18
    if '--work'in sys.argv:
        w=Path(sys.argv[sys.argv.index('--work')+1])
        assert '--write'not in sys.argv
        assert calculate(w)==read('density_seven_low/checked')
        assert run(w)==rec
    print('Lower projection only. Complete outputs:',len(out),'independent rows:',len(targets))
if __name__=='__main__':check()
