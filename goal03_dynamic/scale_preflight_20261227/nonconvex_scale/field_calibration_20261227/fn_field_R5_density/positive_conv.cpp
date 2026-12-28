#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using UU=__uint128_t;U p;
U mul(U a,U b){return U(UU(a)*b%p);}U add(U a,U b){U z=a+b;return z>=p?z-p:z;}U sub(U a,U b){return a>=b?a-b:a+p-b;}
U powm(U a,U b){U x=1;for(;b;b>>=1,a=mul(a,a))if(b&1)x=mul(x,a);return x;}
void ntt(vector<U>&a,U root,bool inverse){
 int n=a.size();for(int i=1,j=0;i<n;i++){int bit=n>>1;for(;j&bit;bit>>=1)j^=bit;j^=bit;if(i<j)swap(a[i],a[j]);}
 if(inverse){U old=root;root=powm(root,p-2);assert(mul(old,root)==1);}
 for(int l=2;l<=n;l<<=1){U w0=powm(root,n/l);for(int i=0;i<n;i+=l){U w=1;for(int j=0;j<l/2;j++){U u=a[i+j],v=mul(a[i+j+l/2],w);a[i+j]=add(u,v);a[i+j+l/2]=sub(u,v);w=mul(w,w0);}}}
 if(inverse){U ni=powm(n,p-2);assert(mul(ni,n)==1);for(U &v:a)v=mul(v,ni);}
}
int main(){ios::sync_with_stdio(false);cin.tie(nullptr);int na,nb,n,start,len,R;cin>>na>>nb>>n>>start>>len>>R;assert((n&(n-1))==0&&n>=na+nb-1&&start>=0&&start+len<=na+nb-1);
 vector<U>A(na),B(nb);for(U &v:A)cin>>v;for(U &v:B)cin>>v;
 for(int r=0;r<R;r++){U root;cin>>p>>root;assert(p<(U(1)<<61)&&p%n==1&&powm(root,n)==1&&powm(root,n/2)==p-1);
 vector<U>a(n),b(n);for(int i=0;i<na;i++)a[i]=A[i]%p;for(int i=0;i<nb;i++)b[i]=B[i]%p;
 ntt(a,root,false);ntt(b,root,false);for(int i=0;i<n;i++)a[i]=mul(a[i],b[i]);ntt(a,root,true);
 cout<<p;for(int i=start;i<start+len;i++)cout<<' '<<a[i];cout<<'\n';}
}
