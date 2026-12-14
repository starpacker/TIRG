from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research030/independent.py').read_text().split('iv.dps=100')[0]
s=s.replace("print('trace'",'''for i in range(10,17):
  a=F(i,10)
  val=(F(H,grid**2)/(2*a+1-a*a)+F(tensor,2*grid)/(6*a+3-a*a))/10**14
  print('bound',i,float(val))
 print('trace' ''')
exec(s)
