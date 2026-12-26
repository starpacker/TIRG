"""Design sensitivities only. No power threshold for reopening."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_replica'))
from movie import F,read,terms,price,rt
def report():
    print(terms('A'))
    for a,b in [('.18','.30'),('.24','.40'),('.26','.43'),('.28','.45'),('.30','.45'),('.31','.49')]:
        for d in ['.079988','.127209']:
            row=price('A',F(a),F(b),F(d))
            print(a,b,d,row['rate'],row['upper'])
if __name__=='__main__':report()
