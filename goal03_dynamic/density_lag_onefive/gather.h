/* Aggregate full signed output words before evaluating their lag response.
   Included immediately before emit() in a temporary compilation of mark.c. */
static uint64_t *keys;
static double *g;
static const double *bnd;
enum { CAPACITY=1<<20 };
static int number[CAPACITY];
static int rank,limit;
static uint64_t count;
API void open_table(int r,int rows,uint64_t*t,double*out){
    memset(number,0,sizeof(number));rank=r;limit=rows;keys=t;g=out;size=0;count=0;
}
API uint64_t stat_table(void){return count;}
static int receive(uint64_t key,double scalar){
    unsigned a=(key*11400714819323198485ULL)>>44;
    while(number[a]&&keys[number[a]-1]!=key)a=(a+1)&(CAPACITY-1);
    if(!number[a]){
        if(size>=limit)return 0;
        keys[size]=key;number[a]=++size;
    }
    double*dst=g+(size_t)(number[a]-1)*rank;
    const double*w=bnd+(size_t)current*rank;
    for(int j=0;j<rank;j++)dst[j]+=scalar*w[j];
    count++;
    return 1;
}
