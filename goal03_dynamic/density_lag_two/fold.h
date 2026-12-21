/* Transport a short signed time basis without storing the rectangular transition. */
API int fold(int n,int depth,int rows,int dim,int used,int cap,const Big*list,
 const double*src,uint32_t*table,uint64_t*keys,double*target){
 for(int t=0;t<n;t++){
    uint64_t word=list[t].key&((1ULL<<44)-1);
    int col=list[t].key>>44;
    if(col>=rows || word==0 || word>=(4ULL<<(7*depth)))return -1;
    uint32_t ix=(uint32_t)((word*11400714819323198485ULL)>>32)%(2*cap);
    while(table[ix] && keys[table[ix]-1]!=word){
        ix++;if(ix==2*cap)ix=0;
    }
    if(!table[ix]){
        if(used==cap)return -2;
        keys[used]=word; table[ix]=++used;
    }
    double*row=target+(size_t)(table[ix]-1)*dim;
    const double*x=src+(size_t)col*dim;
    double v=list[t].w;
    for(int j=0;j<dim;j++)row[j]+=v*x[j];
 }
 return used;
}
