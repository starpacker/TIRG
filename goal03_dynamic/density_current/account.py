"""Do not round positive credits up or negative debits down."""
from pathlib import Path
import sys
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_peak'))
from account import read,baseline,lo,hi,F,json
def run():
    static=read('density_four/post')['bands']['144']['interval']
    peak=read('density_peak/checked')['result']
    end=peak['ranges']['inside']['static']
    fee=F(read('density_current/price')['history'])
    interval=[lo(F(end[0])-fee),hi(F(end[1])+fee)]
    net=lo(F(interval[0])+F(static[0]))
    return dict(unit='1e-6',joint_history=interval,net_lower=net,
        rows={k:lo(v+F(net))for k,v in baseline().items()},
        sign=None,other_histories_unpriced=True,reopen=False,gate_D=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
