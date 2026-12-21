/* Ordered canonical prefixes with completion and squared momentum constraints. */
#include "../density_oct/basis.c"
static byte *result;
static int n0,cut,lim,seen,e[123];
static int walk(byte*h,int n,int sum,int power,int low){
    for(int i=low;i<123;i++){
        if((n&&first[i]<h[0])||(!n&&first[i]!=i))continue;
        int p=sum+w[i],en=power+e[i];
        if(en>cut)continue;
        int x=(p+32)%64;if(x<0)x+=64;x-=32;
        int y=((p-x)/64+32)%64;if(y<0)y+=64;y-=32;
        int z=((p-x)/64-y)/64;
        int r=n0-n-1;
        if(x*x+y*y+z*z>r*(cut-en))continue;
        if(abs(x)+abs(y)+abs(z)>cut-en)continue;
        if(abs(p)>=OFFSET)return -200;
        if(r==2&&!np[OFFSET-p])continue;
        h[n]=i;
        if(r==1){
            int j=look[OFFSET-p];
            if(j<i||en+e[j]>cut)continue;
            if((n0*1487+4500*(en+e[j]))<72000)continue;
            h[n+1]=j;
        }
        int count=n+1+(r==1),valid=1;
        for(int g=0;g<48&&valid;g++){
            byte t[12];
            for(int u=0;u<count;u++){
                byte v=action[g][h[u]];
                int j=u;
                while(j&&t[j-1]>v){t[j]=t[j-1];j--;}
                t[j]=v;
            }
            if(memcmp(t,h,count)<0)valid=0;
        }
        if(!valid)continue;
        if(r==1){
            if(seen>=lim)return -100;
            memcpy(result+seen*n0,h,n0);
            seen++;
        }else{
            int k=walk(h,n+1,p,en,i);
            if(k)return k;
        }
    }
    return 0;
}
API int extra(int n,int c,int size,byte*out){
    REQUIRE(n>=7&&n<=12&&c<=30);
    n0=n;cut=c;lim=size;seen=0;result=out;
    for(int i=0;i<123;i++)e[i]=(s[i]-1487)/4500;
    byte h[12];
    int rc=walk(h,0,0,0,0);
    return rc?rc:seen;
}
