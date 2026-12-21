#include "triple.c"
// Return CSC coefficients in units of -1/6. Lower ranks come from operator.gz.
int lift(int n4,const U*H4,int*ptr,int*row,int*data){
    int idx[22001];
    for(int i=0;i<22001;i++)idx[i]=-1;
    for(int i=0;i<123;i++)idx[mom[i]+M]=i;
    ALLOC(acc,norb,int);
    int pos=0;
    for(int r=0;r<n4;r++){
        const U*h=H4+4*r;
        ptr[r]=pos;
        for(int slot=0;slot<4;slot++){
            U t[3];int l=0;
            for(int i=0;i<4;i++)if(i!=slot)t[l++]=h[i];
            for(int a=0;a<123;a++)for(int b=a;b<123;b++){
                int c=idx[M+mom[h[slot]]-mom[a]-mom[b]];
                if(c<b)continue;
                int v=output(t[0],t[1],t[2],a,b,c);
                if(!acc[v]){assert(pos<4000000);row[pos++]=v;}
                acc[v]+=a==c?1:(a==b||b==c?3:6);
            }
        }
        for(int j=ptr[r];j<pos;j++){data[j]=acc[row[j]];acc[row[j]]=0;}
    }
    free(acc);ptr[n4]=pos;
    return pos;
}
