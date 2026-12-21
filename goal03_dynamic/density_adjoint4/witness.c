/* Independent exposure of the rounded per-word value for verification. */
#include "integer.c"
API L probe(const u8 *h,int n){
    L total=0;int hits;
    for(int i=0;i<n;i++)total+=Q[h[i]];
    return eval(h,n,total,&hits);
}
