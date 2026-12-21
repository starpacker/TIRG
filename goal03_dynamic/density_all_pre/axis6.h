/* Independent discovery of the rank-six orbit table, no previous trial. */
#define LIMIT6 165966
#define FULL6 ((1u<<24)-1)
#define BITS6 ((1ULL<<42)-1)
static uint64_t *hashed;
static B cubic[48][123],rep6[LIMIT6][6];
static int length6;
API int setup6(B*g){
    if(hashed)return -1;
    memcpy(cubic,g,48*123);
    hashed=calloc((1u<<24),sizeof(uint64_t));
    length6=0;
    return !!hashed;
}
static int location(uint64_t w){
    uint32_t x=(w*11400714819323198485ULL)>>40;
    while(hashed[x]&&(hashed[x]&BITS6)!=w)x=(x+1)&FULL6;
    return x;
}
static int axis6(B*Y){
    uint64_t w=0;
    for(int i=0;i<6;i++)w=(w<<7)+Y[i];
    uint64_t h=hashed[location(w)];
    if(h)return (int)(h>>42)-1;
    if(length6>=LIMIT6)return -1;
    int r=length6++;
    memcpy(rep6[r],Y,6);
    for(int a=0;a<48;a++){
        B U[6];
        for(int i=0;i<6;i++){
            int k=i,z=cubic[a][Y[i]];
            while(k&&U[k-1]>z){U[k]=U[k-1];k--;}
            U[k]=z;
        }
        uint64_t key=0;
        for(int i=0;i<6;i++)key=(key<<7)+U[i];
        int p=location(key);
        uint64_t value=key+(((uint64_t)r+1)<<42);
        if(hashed[p]&&hashed[p]!=value)return -1;
        hashed[p]=value;
        if(memcmp(U,rep6[r],6)<0)memcpy(rep6[r],U,6);
    }
    return r;
}
API int dump6(B*out){
    if(!hashed)return -1;
    memcpy(out,rep6,length6*6);
    free(hashed);hashed=NULL;
    return length6;
}
