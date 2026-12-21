/* Unordered common-word aggregation of P1 via deterministic additive buckets. */
#include "wedge_low.c"
typedef struct {byte h[3],n;int next;double mass,rate;} Candidate;
static U tag(int i){
    U x=(i+1)*11400714819323198485ULL;
    return ((x^(x>>17))*0xc2b2ae3d27d4eb4fULL)>>51;
}
static double hval[123],lin,trace;
static double gram(int j,byte *h,int d) {
    if(d==2)return lin*(hval[h[0]]+hval[h[1]])-trace;
    if(d==4)return -(hval[h[0]]+hval[h[1]]+hval[h[2]]+hval[h[3]]);
    if(d!=3)return 0;
    double y=0.;
    for(int i=0;i<3;i++){
        int a=modeid(mode[j]-mode[h[i]]);if(a<0)continue;
        double x=q[a],r=q[h[(i+1)%3]],s=q[h[(i+2)%3]];
        double c=(x+r+s)*.01-.44174-.02*(x*x+r*r+s*s)/(x+r+s);
        y+=2*hval[h[i]]*c;
    }
    return y;
}
#define HM ((1<<20)-1)
static U hash(int n,byte*h){
    U key=1;
    for(int i=0;i<n;i++)key=key*128+h[i];
    return key;
}
API int merged(int j,const Row*rows,int count,int n,double *out,double e){
    double mass=0.,g0=0.,tot=0.,called=0.;int nb=n==7 ? 64:n==6 ? 16:4;
    U *codes=calloc(HM+1,sizeof(U));
    double *vals=calloc(HM+1,sizeof(double));
    int *head=calloc(2*65537*nb,sizeof(int));
    Candidate *pool=calloc(340000,sizeof(Candidate));
    int lim=0;
    for(int a=0;a<123;a++)for(int b=a;b<123;b++)for(int i=-1;i<123;i++){
        if(i>=0&&(i<b||modeid(mode[a]+mode[b]+mode[i])<0))continue;
        int code=mode[a]+mode[b]+(i<0?0:mode[i]);
        U key=tag(a)+tag(b)+(i<0?0:tag(i));
        int l=nb*(code+32768+(i<0?0:65537))+(key&(nb-1));
        CHECK(l>=0&&l<2*65537*nb&&lim<339999);
        Candidate *s=pool+(++lim);
        s->h[0]=a;s->h[1]=b;s->h[2]=i;s->next=head[l];head[l]=lim;
        s->mass=i<0?(a==b?1:2):(a==i?1:(a==b||b==i)?3:6);
        s->rate=q[a]+q[b]+(i<0?0:q[i]);
    }
    lin=e;trace=0;
    for(int i=0;i<123;i++){
        int k=modeid(mode[j]-mode[i]);hval[i]=(k<0)?0.:.04*(q[k]-q[j])/(q[k]+q[j]+q[i]);
        trace+=hval[i]/q[i];
    }
    int maximum=0;int ok=1;
    for(int b=0;b<nb;b++){
        int num=0;
        for(int i=0;i<count;i++){
            Row x=rows[i];
            if(x.n+x.r!=n||(x.v==0&&x.w==0))continue;
            int rem=mode[j];U t=b;
            for(int u=0;u<x.n;u++){rem-=mode[x.h[u]];t-=tag(x.h[u]);}
            if(!x.r&&((t&(nb-1))!=0))continue;
            CHECK(abs(rem)<32768);
            int a=x.r?head[(32768+rem+(x.r==3?65537:0))*nb+(t&(nb-1))]:-1;
            while(a){
                Candidate *v=pool+(a>0?a:0);
                byte h[7];
                int u=0,w=0;
                while(u+w<n){
                    if(u<x.n&&(w>=x.r||x.h[u]<=v->h[w])){h[u+w]=x.h[u];u++;}
                    else {h[u+w]=v->h[w];w++;}
                }
                U code=hash(n,h);
                int pos=(int)((code*11400714819323198485ULL)>>44);
                while(codes[pos]&&codes[pos]!=code)pos=(pos+1)&HM;
                if(!codes[pos]){codes[pos]=code;num++;if(num>990000){ok=0;goto done;}}
                vals[pos]+=x.r?v->mass*(x.v+x.w*v->rate):x.v;
                called++;
                a=v->next;
            }
        }
        if(maximum<num)maximum=num;
        for(int i=0;i<=HM;i++)if(codes[i]){
            byte h[7];
            int k=1;double r=1.;U code=codes[i];
            for(int u=0;u<n;u++){
                h[u]=code&127;code>>=7;
                k=(u&&h[u]==h[u-1])?k+1:1;r*=k/q[h[u]];
            }
            mass+=vals[i]*vals[i]*r;
            if(n<=4){
                double z=1.;for(int u=0;u<n;u++)z/=q[h[u]];
                g0+=gram(j,h,n)*vals[i]*z;
            }
            tot++;codes[i]=0;vals[i]=0.;
        }
    }
done:
    free(codes);free(vals);free(head);free(pool);
    out[0]=mass;out[1]=g0;out[2]=tot;out[3]=called;out[4]=maximum;
    return ok?0:-1;
}
