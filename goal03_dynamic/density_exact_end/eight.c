/* Direct terminal rank eight. Keep the derivative slot, the double annihilation and the diagonal. */
#include "../density_full_drift/drive.c"
typedef struct { U key; double y; } Node;
enum { CAP8=50331648 };
static Node*nodes;
static U counts[4],size8,probes;
static inline U find8(U key){
    U i=((key*11400714819323198485ULL)>>32)*CAP8>>32;
    while(nodes[i].key && nodes[i].key!=key){i++;if(i==CAP8)i=0;probes++;}
    return i;
}
static inline void push8(byte*R,double y,int origin){
    int st;
    U key=minimum(R,8,&st);
    U i=find8(key);
    if(!nodes[i].key){nodes[i].key=key;size8++;}
    nodes[i].y+=y;
    counts[origin]++;
}
typedef struct{byte i,j,k,d;} Tri;
static int lens[123];
static Tri triple[123][3000];
static int start8(void){
    nodes=calloc(CAP8,sizeof(Node));REQUIRE(nodes);
    size8=probes=0;
    memset(counts,0,sizeof(counts));memset(lens,0,sizeof(lens));
    k1=1.974-.824*.824/2;
    for(int x=0;x<123;x++){
        sq[x]=(s[x]-1487)/4500;r[x]=500./s[x];k1-=.5*r[x];
        for(int i=0;i<123;i++){
            int p=OFFSET+w[x]-w[i];
            for(int j=0;j<np[p];j++){
                int a=pa[p][j],b=pb[p][j];
                if(a<i)continue;
                REQUIRE(lens[x]<3000);
                triple[x][lens[x]++]=(Tri){i,a,b,(1+(i==a))*(1+(i==b)+(a==b))};
            }
        }
    }
    return 0;
}
static void pass8(const Field*v){
    U tag=v->tag;
    int n=tag>>56;
    if(n<6)return;
    byte h[8];double coeff[8];
    double diag=0;
    for(int j=n-1;j>=0;j--){
        h[j]=tag&127;tag>>=7;
        coeff[j]=v->g-v->e[j]+v->z;
        diag+=coeff[j];
    }
    if(n==8)push8(h,k1*diag,3);
    for(int j=0;j<n;j++){
        int x=h[j];
        byte a[8];memcpy(a,h,j);memcpy(a+j,h+j+1,n-1-j);
        if(n==6)for(int k=0;k<lens[x];k++){
            Tri t=triple[x][k];
            a[5]=t.i;a[6]=t.j;a[7]=t.k;
            push8(a,-coeff[j]/t.d,0);
        }
        if(n==7){
            int p=OFFSET+w[x];
            for(int k=0;k<np[p];k++){
                int y=pa[p][k],z=pb[p][k];
                a[6]=y;a[7]=z;
                push8(a,coeff[j]*b2(x,y,z)*(2-(y==z)),1);
            }
        }
        if(n==8)for(int k=0;k<j;k++){
            int y=h[k],p=OFFSET+w[x]+w[y];
            byte b[8];memcpy(b,a,k);memcpy(b+k,a+k+1,6-k);
            double v=-coeff[j]*r[y]-coeff[k]*r[x];
            for(int l=0;l<np[p];l++){
                b[6]=pa[p][l];b[7]=pb[p][l];
                push8(b,v/(1+(b[6]==b[7])),2);
            }
        }
    }
}
API int all8(const char*input,const char*basis,const char*dest,U*stats,double*out){
    REQUIRE(!start8());
    FILE*f=fopen(input,"rb");REQUIRE(f);
    Field v;int t=0;
    while(fread(&v,sizeof(Field),1,f)){
        pass8(&v);
        if(!(++t%200000)){
            fprintf(stderr,"%d %llu\n",t,(unsigned long long)size8);fflush(stderr);
        }
    }
    REQUIRE(feof(f)&&!fclose(f));
    f=fopen(basis,"rb");REQUIRE(f);
    FILE*o=fopen(dest,"wbx");REQUIRE(o);
    byte row[16];
    U found=0,total=0;
    while(fread(row,16,1,f)){
        total++;
        U key=pack(row,8),i=find8(key);
        int st;
        REQUIRE(key && minimum(row,8,&st)==key && st*row[14]==48);
        if(nodes[i].key)found++;
        double y=nodes[i].y,q0=0,v=st/48.;int j0=0;
        for(int j=0,m=0;j<8;j++){
            int x=row[j];
            m=j&&x==row[j-1]?m+1:1;
            q0+=s[x]/500.;j0+=sq[x];v*=m*r[x];
        }
        REQUIRE(!(j0&1) && j0<=72);
        out[j0]+=v*y*y;
        out[73+j0]+=v*y*y/q0;
        REQUIRE(fwrite(&y,8,1,o)==1);
    }
    REQUIRE(total==N && found==size8 && feof(f)&&!fclose(f)&&!fclose(o));
    free(nodes);
    memcpy(stats,counts,sizeof(counts));stats[4]=found;stats[5]=probes;
    return 0;
}
