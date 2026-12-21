#define ADD_SOURCE 1
#define EXTRA 1
static int add_source(unsigned char*,int,int,double*);
#include "../density_phase_current/trace.c"
static U *newkeys;
static I *newterms;
static int length,pos1;
API void addinit(int n,U*keys,I*values){
    newkeys=keys;newterms=values;length=n;pos1=0;
}
static int add_source(byte*h,int n,int orbit,double*z){
    U key=((U)n<<56)+pack(h,n);
    if(pos1==length)return 0;
    REQUIRE(key<=newkeys[pos1]);
    if(key==newkeys[pos1]){
        double v=(double)newterms[pos1]/((U)1<<58);
        REQUIRE(fabs(v)<3200);
        z[1]+=v/orbit;
        pos1++;
    }
    return 0;
}
API int left(void){return length-pos1;}
