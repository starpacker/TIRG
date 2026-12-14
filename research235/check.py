from pathlib import Path
root=Path(__file__).resolve().parents[1]
rows=[]
s0=(root/'research234/mom.py').read_text().rsplit('exec(s)',1)[0]
exec(s0)
exec(s.replace(' def cross',' rows.append((M,raw))\n def cross'))
assert len(rows)==64
for w in range(8,25):
 C=F(1)
 for M,sd in rows:
  y=w*w*M
  C=up(C*(1-y+y*y/2)+w*w*sd)
 print(w,float(C),float((1-C-w*w*(X-F('.050'))/2-F(w*w,800))/2))
