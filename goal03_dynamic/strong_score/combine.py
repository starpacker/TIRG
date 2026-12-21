"""Apply the original balance identity with revised prices."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'balance'))
import move
def run():
    units=move.load('strong_score/units')
    if '--propose' in sys.argv:return move.propose(units)
    output=move.run(units,move.load('strong_score/params'))
    output['pair_balance']=move.load('pair_balance/combined')['full']['sector_upper']
    assert F(output['full']['sector_upper'])<F(output['pair_balance'])
    return output
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
