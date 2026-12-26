"""Outward rank-six original R0 plus Gaussian gradient/two-form split.
Use same original signed integer contraction and complete orbit enumeration.
"""
import os,sys,ctypes as ct,subprocess,json,time
from pathlib import Path
from fractions import Fraction as F
ROOT=Path('/tmp/tirg-active/goal03_dynamic')
SRC=Path('/tmp/tirg-restore-addons/goal03_dynamic/density_hodge_product')
sys.path[:0]=[str(ROOT/'density_hodge_second'),str(SRC)]
import euclid_full_residual as er
from euclid_full_residual import entries,vectors,group,hd,ip,encode,generate,lab,mass,fac
here=Path(__file__).resolve().parent
def compile():
 src=(SRC/'euclid_full_residual.c').read_text().replace('#include "../density_oct/basis.c"','#include "'+str(ROOT/'density_oct/basis.c')+'"')
 start=src.index('static int collect(');end=src.index('static int enumerate(',start)
 old=src[start:end]
 new=r"""
static I PB[7][7][NB],TB[7][7][NB];
/* All inputs are d! times an ordered Wick coefficient on the 2^52 grid. */
static int massadd(const byte*t,int d,int size,I x,int kind){
 I m=x*x*size;
 int div=fac[d];
 for(int j=0,b=1;j<d;j++){
  b=j&&t[j]==t[j-1]?b+1:1;div*=b;
  int q=s[t[j]];m=m/q*500+(m%q*500+q-1)/q;
 }
 m=(m+div-1)/div;
 int sums[64]={0};byte lens[64]={0};
 for(int j=0;j<(1<<d);j++){
  if(j){int p=j&(j-1);sums[j]=sums[p]+w[t[__builtin_ctz(j)]];lens[j]=lens[p]+1;}
  int g=coord[OFFSET+sums[j]];REQUIRE(g>=0&&g<NB);
  I *cell=kind==0?&bins[d][lens[j]][g]:kind==1?&PB[d][lens[j]][g]:&TB[d][lens[j]][g];
  REQUIRE(*cell<((I)1<<124));*cell+=m;
 }
 return 0;
}
static int collect(byte*h,int n,int size){
 int d=n-1;seen[n][0]++;seen[n][1]+=size;
 I r[7]={0};L e[7]={0};
 I numerator=0,errsum=0;int qsum=0;
 for(int i=0;i<n;i++){
  if(i&&h[i]==h[i-1]){r[i]=r[i-1];e[i]=e[i-1];}
  else{
   byte t[7];int j0=0;for(int j=0;j<n;j++)if(j!=i)t[j0++]=h[j];
   int rc=deriv(122-h[i],t,d,&r[i],&e[i]);REQUIRE(!rc);
  }
  qsum+=s[h[i]];numerator+=r[i]*s[h[i]];errsum+=(I)e[i]*s[h[i]];
 }
 I p0=((numerator<0?-numerator:numerator)+errsum+qsum-1)/qsum;
 for(int i=0;i<n;i++){
  if(i&&h[i]==h[i-1])continue;
  byte t[7];int j0=0;for(int j=0;j<n;j++)if(j!=i)t[j0++]=h[j];
  I x=(r[i]<0?-r[i]:r[i])+e[i];REQUIRE(x<((I)1<<58));
  int rc=massadd(t,d,size,x,0);if(rc)return rc;
  rc=massadd(t,d,size,p0,1);if(rc)return rc;
  for(int j=0;j<n;j++){
   if(h[j]==h[i]||(j&&h[j]==h[j-1]))continue;
   I z=r[i]-r[j];z=(z<0?-z:z)+e[i]+e[j];
   z=(z*500+qsum-1)/qsum;
   j0=0;for(int l=0;l<n;l++)if(l!=i&&l!=j)t[j0++]=h[l];
   rc=massadd(t,d-1,size,z,2);if(rc)return rc;
  }
 }
 return 0;
}
API int aux(int d,I*pb,I*tb){
 REQUIRE(d>=1&&d<=6);
 memcpy(pb,PB[d],sizeof(PB[0]));memcpy(tb,TB[d-1],sizeof(TB[0]));return 0;
}
"""
 src=src[:start]+new+src[end:]
 dest=here/'rank6_exact.c';dest.write_text(src)
 dll=here/'rank6_exact.so';subprocess.run(['cc','-O3','-shared','-fPIC',str(dest),'-o',str(dll)],check=True)
 a=ct.CDLL(str(dll));P=ct.c_void_p;t=ct.c_int
 a.init.argtypes=[P]*3;a.prepare.argtypes=[t,P,P];a.run.argtypes=[t,P,P];a.aux.argtypes=[t,P,P]
 assert a.init(ip(encode(h)for h in vectors),ip(int(500*hd.q[h])for h in vectors),b''.join(g[:123]for g in group))==0
 assert a.prepare(11592,entries(),ip(generate()))==0
 return a
def readbuf(buf,d):
 rows=[]
 for j in range(d+1):
  row=[]
  for i,k in enumerate(lab):
   off=(2048*j+i)*16
   m=int.from_bytes(buf.raw[off:off+16],'little',signed=True)
   assert m>=0
   if m:row.append([list(k),m,mass.orbits(k)])
  rows.append(row)
 assert len({F(sum(m for k,m,o in row),__import__('math').comb(d,j))for j,row in enumerate(rows)})==1
 return rows
def main():
 a=compile();print('initialized',flush=True)
 for d in (6,5):
  b,p,t=[ct.create_string_buffer(7*2048*16)for _ in range(3)];counts=(ct.c_int64*2)()
  start=time.time();assert a.run(d+1,b,counts)==0;assert a.aux(d,p,t)==0
  stats=er.read('density_phase_audit/counts');assert counts[:]==[stats[k][d+1]for k in ('orbit','oriented')]
  out=dict(counts=counts[:],R=readbuf(b,d),P=readbuf(p,d),T=readbuf(t,d-1))
  file=here/f'exact_rank{d}.json';file.write_text(json.dumps(out,separators=(',',':')))
  print(d,counts[:],{key:float(F(fac(d-int(key=='T'))*sum(m for k,m,o in out[key][0]),(1<<104)))for key in ('R','P','T')},'seconds',time.time()-start,flush=True)
 a.release()
if __name__=='__main__':main()
