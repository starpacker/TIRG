"""Same quantitative chain with a smaller deterministic remainder on the same events."""
from pathlib import Path
import json,sys,subprocess
from quantitative import root,prepare,calculate,F
def collect():
    src=Path(__file__).resolve()
    s=subprocess.check_output([sys.executable,'-X','utf8','-u','-B',str(src),'--collect']).decode().strip().splitlines()
    print('\n'.join(s[:-1]),flush=True)
    assert s[-1].startswith('receipt ')
    d={k:F(x) for k,x in json.loads(s[-1][8:]).items()}
    print('component thermal',{k:float(v) for k,v in d.items()},flush=True)
    return d
if __name__=='__main__':
    assert __debug__ and sys.argv[1:] in ([],['--collect'])
    if sys.argv[1:]:
        sys.path.insert(0,str(root/'partition_arc'))
        import thermal_norm
        print('receipt '+json.dumps(thermal_norm.collect(),default=str))
    else:print(json.dumps(calculate(prepare(collect())),default=str))
