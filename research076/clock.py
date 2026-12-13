from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=(root/'research075/clock.py').read_text().replace('exec(s)','')
exec(src)
s=s.replace(' X=up(X+2*M)', ''' if j:
  b=sum((1-F('.00268'))**i for i in range(j))/j
  newM=up(M-(1+eps)*u*(err+b*F('.933')*gap-sqrt(v*F('.067'))))
  assert 0<newM<M
 else:newM=M
 X=up(X+2*newM)''')
exec(s)
