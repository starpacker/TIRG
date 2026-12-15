from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research286/check.py').read_text().split('def certify')[0])
dx0=R('.00064')
folder=root/'research340'
E={int(i):R(int(a))/10**36 for i,a in csv.reader(open(root/'research338/excess.csv'))}
table={int(i):(R(0),R(int(a))/10**32,R(int(b))/10**32) for i,a,b in csv.reader(open(folder/'cost.csv'))}
src2=src[src.index('def bound'):src.index(' t=iv.exp(-s/2)')].replace('B,h,J,','B,h,J,D,').replace('R(J)/1000','R(J)*dx0')
src2+=' a=s\n'+src[src.index(' k=a-R(B)'):src.index(' back=table')].replace('R(B)/1000','R(B)*dx0')
src2+="""
 back=table[D][2]
 assert B<D and B in E
 grid=[i for i in E if B<=i<=D]
 for j,i in zip(grid,grid[1:]):
  u=R(j-B)*dx0
  v=R(i-B)*dx0
  back+=iv.exp(k)*(iv.exp(v/h)-iv.exp(u/h)+iv.exp(-u)-iv.exp(-v))*E[j]
"""+src[src.index(' ans=C*'):]
exec(src2)
z=(root/'research286/check.py').read_text()
exec(z[z.index('def certify'):z.index("certify('.000")])
certify('.00055590','.59','2.111','3.99','4.4353',(444,'.11078',446,1560),(762,'.16948',660,4675))
certify('.00185556','.504','1.762','3.487','4.3012',(414,'.09143',410,1130),(634,'.1749',590,4675))
