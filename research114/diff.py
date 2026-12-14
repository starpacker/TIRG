from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research042/check.py').read_text().split('from decimal')[0])
for i in range(10,19):
 a=F(i,10)
 val=(H/(2*a+1-a*a)+F(T,2*10**7)/(6*a+3-a*a))/10**14
 print('diff',i,float(val))
