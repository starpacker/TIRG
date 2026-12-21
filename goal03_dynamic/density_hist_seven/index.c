#include "../density_hist_six/rank.c"
typedef struct {U a,b,c;} Slot;
static Slot*tags;
static int begin3[22002],pos[321000];
static U tri[321000][3],*basis7,*mult7;
static inline int code7(U a,U b,U c,U d,U e,U f,U g){
    int loc=C[a][1]+C[b+1][2]+C[c+2][3]+C[d+3][4];
    int end=C[e][1]+C[f+1][2]+C[g+2][3];
    return offset[loc]+pos[end];
}
static inline int look(Slot*p){
    uint32_t z;memcpy(&z,p,4);return (z&16777215)-1;
}
static inline int orbit(U a,U b,U c,U d,U e,U f,U g){
    // Odd-even merge 4 and 3 with eighth input treated as +infinity.
    CMP(a,e);CMP(c,g);CMP(c,e);CMP(b,f);CMP(d,f);CMP(b,c);CMP(d,e);CMP(f,g);
    int z=code7(a,b,c,d,e,f,g);
    assert(a<=b&&b<=c&&c<=d&&d<=e&&e<=f&&f<=g);
    assert(z>=0&&z<nwords);
    int t=look(tags+z);assert(t>=0&&t<norb);return t;
}
static inline int index7(const U*h){
    return code7(h[0],h[1],h[2],h[3],h[4],h[5],h[6]);
}
int prepare(const int*s,const U*g){
    assert(sizeof(Slot)==3);
    group=g;
    for(int i=0;i<130;i++){
        C[i][0]=1;
        if(i)for(int j=1;j<=4;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];
    }
    for(int i=0;i<123;i++){
        mom[i]=s[i];assert(mom[i]==-s[122-i]&&abs(s[i])<3200);
        for(int j=i;j<123;j++)for(int k=j;k<123;k++)begin3[M+s[i]+s[j]+s[k]+1]++;
    }
    for(int p=1;p<=22001;p++)begin3[p]+=begin3[p-1];
    assert(begin3[22001]==C[125][3]&&begin3[22001]<321000);
    int cursor[22001]={0};
    for(int i=0;i<123;i++)for(int j=i;j<123;j++)for(int k=j;k<123;k++){
        U w[3]={i,j,k};
        int p=M+s[i]+s[j]+s[k];
        int r=cursor[p]++;
        assert(r<1600);
        pos[code(w,3)]=r;
        memcpy(tri[begin3[p]+r],w,3);
    }
    ALLOC(front,22001*123,uint16_t);
    for(int p=0;p<=22000;p++){
        int k=begin3[p];
        for(int d=0;d<123;d++){
            while(k<begin3[p+1]&&tri[k][0]<d)k++;
            front[p*123+d]=k-begin3[p];
        }
    }
    offset=malloc(C[126][4]*sizeof(int));assert(offset);
    int total=0;
    for(int a=0;a<123;a++)for(int b=a;b<123;b++)for(int c=b;c<123;c++)for(int d=c;d<123;d++){
        int p=M-s[a]-s[b]-s[c]-s[d];
        int z=C[a][1]+C[b+1][2]+C[c+2][3]+C[d+3][4];
        if(p<0||p>22000){offset[z]=-2000;continue;}
        int l=front[p*123+d];
        offset[z]=total-l;
        total+=begin3[p+1]-begin3[p]-l;
    }
    assert(total==112032328);
    nwords=total;norb=0;
    tags=calloc(total+1,sizeof(Slot));assert(tags);
    basis7=malloc(2800000*7);mult7=calloc(2800000,1);
    int filled=0;
    for(int a=0;a<123;a++)for(int b=a;b<123;b++)for(int c=b;c<123;c++)for(int d=c;d<123;d++){
        int p=M-s[a]-s[b]-s[c]-s[d];
        if(p<0||p>22000)continue;
        U h[7]={a,b,c,d};
        for(int y=begin3[p]+front[p*123+d];y<begin3[p+1];y++){
            memcpy(h+4,tri[y],3);
            if(look(tags+index7(h))>=0)continue;
            assert(norb<2800000);
            int j=norb+1;
            memcpy(basis7+7*norb,h,7);
            for(int k=0;k<48;k++){
                U w[7];transform(h,w,7,k);
                int at=index7(w);assert(at>=0&&at<total);
                Slot *r=tags+at;
                if(look(r)==-1){*r=(Slot){j,j>>8,j>>16};mult7[norb]++;filled++;}
                else assert(look(r)==norb);
            }
            assert(mult7[norb]&&48%mult7[norb]==0);
            norb++;
        }
    }
    free(front);
    assert(filled==total);
    fprintf(stderr,"orbits %d of %d\n",norb,nwords);fflush(stderr);
    return norb;
}
void done7(void){
    free(offset);free(tags);free(basis7);free(mult7);
}
