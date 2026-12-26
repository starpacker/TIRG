"""Full independent rank-six coefficient replay on separately generated canonical stream.
Top degree has no contractions; enumerate field subset first, then output slot.
"""
import sys,ctypes as ct,subprocess,json,time
from pathlib import Path
from fractions import Fraction as F
import runpy,types
rr=types.SimpleNamespace(**runpy.run_path(str(Path(__file__).resolve().parent/'rank6_exact.py')))
here=rr.here
base=rr.SRC/'euclid_full_residual.c'
src=base.read_text().replace('#include "../density_oct/basis.c"','#include "'+str(rr.ROOT/'density_oct/basis.c')+'"')
extra=r"""
static I resbins[3][7][NB];
static int put_alt(const byte*t,int d,int size,I x,int kind){
 int mul=1;for(int i=0,b=1;i<d;i++){b=i&&t[i-1]==t[i]?b+1:1;mul*=b;}
 I a=x*x*size;int den=fac[d]*mul;
 /* Alternative outward order: combinatorial divide before covariance divisions. */
 a=a/den+(a%den!=0);
 for(int j=d-1;j>=0;j--)a=(a/s[t[j]])*500+((a%s[t[j]])*500+s[t[j]]-1)/s[t[j]];
 for(int mask=0;mask<(1<<d);mask++){
  int p=OFFSET;for(int j=0;j<d;j++)if(mask>>j&1)p+=w[t[j]];
  int j=__builtin_popcount(mask),g=coord[p];REQUIRE(g>=0&&g<NB);
  I *cell=&resbins[kind][j][g];REQUIRE(*cell<((I)1<<124));*cell+=a;
 }
 return 0;
}
API int replay(const char*path,I*out,L*stats){
 FILE*f=fopen(path,"rb");REQUIRE(f);
 unsigned char row[24];U prev=0;L cnt=0,oriented=0,coefcnt=0;
 while(fread(row,24,1,f)==1){
  byte*h=row;REQUIRE(row[7]==128);
  int sum=0;for(int j=0;j<7;j++){REQUIRE(h[j]<123&&(!j||h[j]>=h[j-1]));sum+=w[h[j]];}
  REQUIRE(!sum);U key=pack(h,7);REQUIRE(!cnt||key>prev);prev=key;
  int st;REQUIRE(minimum(h,7,&st)==key&&st&&48%st==0);
  int size=48/st;oriented+=size;cnt++;
  I ys[7]={0};
  for(int mask=0;mask<128;mask++){
   int u=__builtin_popcount(mask);if(u!=3&&u!=4)continue;
   byte Ls[4],Rs[3];int t=0,inc=0;
   for(int j=0;j<7;j++)if(mask>>j&1){Ls[t++]=h[j];inc+=w[h[j]];}
   int a=look[OFFSET+inc];if(a<0)continue;
   int l=rank4(Ls,u);L v=C0[l];
   if(!v)continue;
   int d=6-u,fac0=fac[u]*fac[d];
   for(int i=0;i<7;i++)if(!(mask>>i&1)){
    int n=0;for(int j=0;j<7;j++)if(j!=i&&!(mask>>j&1))Rs[n++]=h[j];
    int k=122-h[i],r=rank4(Rs,d);
    L q=K0[k*B3+r];
    ys[i]+=(I)fac0*((I)v*q/GRID);
   }
  }
  I p=0,e=0;int lam=0;L ers[7]={0};
  for(int i=0;i<7;i++){
   if(i&&h[i]==h[i-1]){REQUIRE(ys[i]==ys[i-1]);ers[i]=ers[i-1];}
   else{
    byte H[6];int n=0;for(int j=0;j<7;j++)if(j!=i)H[n++]=h[j];
    I x;L ee;REQUIRE(!deriv(122-h[i],H,6,&x,&ee)&&x==ys[i]&&ee==17280);
    ers[i]=ee;coefcnt++;
   }
   p+=ys[i]*s[h[i]];e+=(I)ers[i]*s[h[i]];lam+=s[h[i]];
  }
  I pp=((p<0?-p:p)+e+lam-1)/lam;
  for(int i=0;i<7;i++){
   if(i&&h[i]==h[i-1])continue;
   byte H[6];int n=0;for(int j=0;j<7;j++)if(j!=i)H[n++]=h[j];
   I x=(ys[i]<0?-ys[i]:ys[i])+ers[i];int rc=put_alt(H,6,size,x,0);if(rc)return rc;
   rc=put_alt(H,6,size,pp,1);if(rc)return rc;
   for(int j=0;j<7;j++){
    if(h[i]==h[j]||(j&&h[j]==h[j-1]))continue;
    I v=ys[i]-ys[j];v=(v<0?-v:v)+ers[i]+ers[j];v=(500*v+lam-1)/lam;
    n=0;for(int l=0;l<7;l++)if(l!=i&&l!=j)H[n++]=h[l];
    rc=put_alt(H,5,size,v,2);if(rc)return rc;
   }
  }
  if(cnt%500000==0){fprintf(stderr,"%lld words verified\n",(long long)cnt);fflush(stderr);}
 }
 REQUIRE(feof(f));fclose(f);memcpy(out,resbins,sizeof(resbins));
 stats[0]=cnt;stats[1]=oriented;stats[2]=coefcnt;return 0;
}
"""
p=here/'audit_rank6_stream.c';p.write_text(src+extra);lib=here/'audit_rank6_stream.so'
subprocess.run(['cc','-O3','-shared','-fPIC',str(p),'-o',str(lib)],check=True)
a=ct.CDLL(str(lib));P=ct.c_void_p;t=ct.c_int
a.init.argtypes=[P]*3;a.prepare.argtypes=[t,P,P];a.replay.argtypes=[ct.c_char_p,P,P]
assert a.init(rr.ip(rr.encode(h)for h in rr.vectors),rr.ip(int(500*rr.hd.q[h])for h in rr.vectors),b''.join(g[:123]for g in rr.group))==0
assert a.prepare(11592,rr.entries(),rr.ip(rr.generate()))==0
buf=ct.create_string_buffer(3*7*2048*16);st=(ct.c_int64*3)()
print('initialized',flush=True)
file=here.parent/'pair_joint_finite/compact7.bin'
assert file.stat().st_size==24*2361188
rc=a.replay(str(file).encode(),buf,st);assert rc==0,rc
assert st[0]==2361188 and st[1]==112032328
orig=json.load(open(here/'exact_rank6.json'));info={}
data={}
for it,key in enumerate('RPT'):
 d=5 if key=='T'else 6;v=ct.create_string_buffer(buf.raw[it*7*2048*16:(it+1)*7*2048*16])
 x=rr.readbuf(v,d)
 dif=0;cnt=0;maxratio=0.
 for x0,y0 in zip(x,orig[key]):
  x1={tuple(a):m for a,m,n in x0};y1={tuple(a):m for a,m,n in y0}
  for j in x1.keys()|y1.keys():
   aa=x1.get(j,0);bb=y1.get(j,0)
   dif=max(dif,abs(aa-bb));cnt+=1
   if aa or bb:maxratio=max(maxratio,abs(aa-bb)/max(aa,bb))
 info[key]=dict(bins=cnt,max_grid_difference=dif,max_relative_difference=maxratio)
 data[key]=x
print('counts',st[:],info,flush=True)
(here/'audit_rank6_stream.json').write_text(json.dumps(dict(status='PASS',scope='all rank6 native signed coefficients independently replayed plus alternate outward grid bins',counts=st[:],bin_differences=info),indent=2))
(here/'audit_rank6_alt_bins.json').write_text(json.dumps(data,separators=(',',':')))
a.release()
