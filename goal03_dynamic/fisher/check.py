"""Exact replay. A price floor concerns the nonnegative dual only."""
from model import *
assert __debug__
def run():
    certificates={}
    for p in [3,4]:
        rows=json.loads((here/f'9_{p}.json').read_bytes())
        certificates[p]=verify(9,p,F(1,10),rows)
    floors={}
    for K,a in zip(mm.K,'adc'):
        floors[K]={}
        for p in [3,4]:
            d=F(forward[str(K)]['D'][p])**2
            ref=F(direct['Dminus2'][a][p])
            ratio=10*d/ref
            assert ratio>F('2.5')
            floors[K][p]=dict(input_square=str(d),rate_floor_times_10=str(ratio*10**6//1)+'/1000000')
    return dict(certificates=certificates,method_lower=floors)
if __name__=='__main__':print(json.dumps(run(),indent=2))
