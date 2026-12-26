"""Rational majorants for extra operations after the archived table/basis audit."""
from terms import root,F,sys,json
def run():
    p=F('1e-12')
    for n,r in ((8,'.001'),(17,'.002'),(26,'.003'),(35,'.004'),(53,'.006'),(132,'.016')):
        assert F(n,2**53-n)<F(r)*p
    assert 11**2*F('.016')+22*F('.02')<F('2.4')
    assert 121*(F('.01')+F('.033')*F('.016'))+2*11*F('.033')*F('.02')<F('1.4')
    assert 157000+24000+25+F('.004')*2100000<190000
    assert F('.26')*112*121/6+3*112*11*F('.28')/6+F('.004')*3000+20<1000
    assert 7500+2700+F('.006')*430000+10<13000
    assert 13000+F('.009')*430000<17000
    assert 112*F('.28')+F('.001')*700+F('.025')*700+F('.006')*750+F('.009')*750+10<120
    assert F('.016')*2+F('.02')*F('.142')+F('.001')*2<1
    assert 130000**2*2<190000**2 and F('11.974')*130000**2>430000**2
    assert 2*F('8.5')**2+F('8.5')*190000/2<810000
    assert F('.003')*810000<2431
    assert 2*2431+F('.000112')*1620000<5100
    assert (5100**2+4862**2)<7100**2 and 7100+F('.001')*3300000<14000
    assert F('.002')*810000+(2*2431+14000)/2+F('.002')*4000000<22000
    assert 190000+22000+F('.001')*4000000<400000
    assert F('2.4')+F('8.5')*F('.07')+F('.001')*151<100
    assert F('.001')*151+F('2.4')<100
    assert F('.001')*122+F('.05')<1000
    return dict(raw0='1.90e-7',raw1='1e-9',base2='5e-14',raw3='1e-14',
                input_g='1.70e-8',input_d='1e-12',support='2.20e-8',
                guard=['4e-7','4e-7','1e-9','1e-12','rounded up'])
if __name__=='__main__':
    v=run();print(v)
    p=root/'budget.json'
    if '--write'in sys.argv:
        with p.open('x')as f:json.dump(v,f,indent=1);f.write('\n')
    else:assert v==json.loads(p.read_bytes())
