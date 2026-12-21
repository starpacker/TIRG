"""Use the same mixed polynomial test for orders 16 through 24."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'grad_y'))
from field import *
sys.path.insert(0,str(here.parent/'stein_perp'))
import coupled as c
import weighted as wg

def run():
    c.quartic()
    prices={p:B[p]/9 for p in range(16,29,2)}
    results={}
    for p in range(16,25,2):
        # Thinning the candidate lists does not alter the exact checks.
        radial=[v for v in c.candidates(p,'radial') if v[-1][0]>=14 and v[-1][2] in (0,4,6,F('6.25')) and v[-1][1] in (F('.2'),F('.25'),F('.30'))]
        perp=[v for v in c.candidates(p,'perp') if v[-1][0]>=14 and v[-1][2]==0]
        steps={}
        y=prices[p]
        for j in range(2,p//2+1):
            env=c.envelope(p,j,prices)
            x,r=c.certify(p,j,y,radial,perp,env)
            assert x<y
            entry=wg.certify_gradient(p,j,y,x,radial,perp,env)
            steps[j]=dict(moment=r,gradient=entry)
            y=x
        results[p]=dict(new=show(up(y,p)),steps=steps)
    return results

if __name__=='__main__':print(json.dumps(run(),indent=1))
