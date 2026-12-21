"""Rational checks of the scalar/vector error budget. One unit = 1e-12."""
from fractions import Fraction as F
from pathlib import Path
import sys,re,json
here=Path(__file__).resolve().parent
def run():
    p=F('1e-12')
    for n,t in [(8,'.001'),(17,'.002'),(26,'.003'),(35,'.004'),(53,'.006'),
                (80,'.009'),(125,'.015'),(132,'.016'),(650,'.075'),(2220,'.26')]:
        assert F(n,2**53-n)<F(t)*p
    rec={}
    def bound(name,expr,maxval):
        src=re.sub(r'(?<![\w.])(\d*\.\d+|\d+)(?![\w.])',r'F("\1")',expr)
        t=eval(src,{'F':F,'__builtins__':{}},rec)
        limit=F(str(maxval))
        assert 0<=t<limit,(name,float(t),float(limit))
        rec[name]=limit
    bound('f','.02+.025*10.001','.28')
    bound('x','f+.0002*114','.31')
    bound('u','.02+2.45*10.001*(.01+.002*1.42)','.34')
    bound('zm','.02+.0005*10.001','.026')
    bound('rad','.02+.0003*12+.016*11','.21')
    bound('ex','rad+.0002*8','.22')
    bound('e','10.25*ex+.0003*80','2.4')
    bound('phi','10.25*8*(8+3.5)*ex+.002*4000',222)
    bound('triple','2*.075*711*11**3+3*711*11**2*zm+620*.01*11**3',157000)
    bound('quartic','(4*112**2*11*x+.26*112**2*11**2)/24',24000)
    bound('linquad','(2*11*.03+.016*121)*2+.01*(121+23)+.03*7+.003*350',10)
    bound('logw','phi+triple+quartic+linquad+.004*2100000',190000)
    bound('g','(3*25**2*u+3*112**2*x)/6+.001*25000',2100)
    bound('avg','g+.01*25000+.26*25000',8900)
    bound('pair','1.42*(2*11*zm*166+.01*117*121+.016*166*121)+.016*25100',1200)
    bound('A','3.47*(avg+pair+.01*11+3*.02+.002*25100)',36000)
    bound('rv','2*11*zm*3*64+.01*121*64+.009*3*121*64',410)
    bound('rt','16*rv+.002*400000',7500)
    bound('gr','(3*112**2*11*x/11)/6+.001*25000+.025*25000',2700)
    bound('other','2*(11*e+80*.03)+.01*25+.03*7+.003*2500',70)
    bound('score','rt+gr+other+.006*430000',13000)
    bound('scoreNorm','score+.009*430000',17000)
    assert 10*F(111,10)+F('.824')<112
    assert (112**2+25**2)*11<24500*6
    assert 16*64*3*121<400000
    assert 2*711*11**3+70000+4000+350<2100000
    assert rec['logw']*p<F('1e-6') and rec['A']*p<F('1e-7') and rec['scoreNorm']*p<F('2e-6')
    return {k:str(v) for k,v in rec.items()}
if __name__=='__main__':
    out=run();print(out)
    file=here/'budget.json'
    if '--write'in sys.argv:
        with file.open('x')as f:json.dump(out,f,indent=1);f.write('\n')
    else:assert out==json.loads(file.read_bytes())
