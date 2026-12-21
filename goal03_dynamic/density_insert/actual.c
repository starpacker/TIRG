/* Add the two and three-birth routes of degrees at most five to the small table. */
#include "small.c"
static int amplify(const Cell**u,int n){
    int m,K,nz;double weight;byte h[7];
    REQUIRE(!prep(u,n,h,&m,&weight,&K,&nz));
    if(m>5)return 0;
    double c[7][NODES];
    for(int j=0;j<m;j++){
        int x=h[j],e=K-energy[x];
        byte a[7];
        memcpy(a,h,j);memcpy(a+j,h+j+1,m-j-1);
        for(int t=0;t<NODES;t++)c[j][t]=u[t][n].all-u[t][n].early[j];
        if(m<5){
            int p=OFFSET+w[x];
            for(int k=0;k<np[p];k++){
                int y=pa[p][k],z=pb[p][k];
                a[m-1]=y;a[m]=z;
                double v=eval_at(c[j],m+1,e+energy[y]+energy[z]);
                put(a,m+1,v*quad(x,y,z)*(2-(y==z)));
            }
        }
        if(m<4){
            for(int i=0;i<123;i++){
                int p=OFFSET+w[x]-w[i];
                for(int k=0;k<np[p];k++){
                    int y=pa[p][k],z=pb[p][k];if(y<i)continue;
                    a[m-1]=i;a[m]=y;a[m+1]=z;
                    double v=eval_at(c[j],m+2,e+energy[i]+energy[y]+energy[z]);
                    put(a,m+2,-v/((1+(i==y))*(1+(y==z)+(i==z))));
                }
            }
        }
        for(int k=0;k<j;k++){
            int y=h[k],p=OFFSET+w[x]+w[y];
            byte b[7];
            memcpy(b,a,k);memcpy(b+k,a+k+1,m-k-2);
            for(int l=0;l<np[p];l++){
                int z=pa[p][l],i=pb[p][l],d=e-energy[y]+energy[z]+energy[i];
                b[m-2]=z;b[m-1]=i;
                double v=vv[y]*eval_at(c[j],m,d)+vv[x]*eval_at(c[k],m,d);
                put(b,m,-v/(1+(z==i)));
            }
        }
    }
    return 0;
}
API int actual(const char*const*paths,const double*weights,const char*orig,const char*dst){
    REQUIRE(!preprocess(weights));entries=visits=0;
    dict=calloc(TICK,sizeof(Slot));REQUIRE(dict);
    FILE*f=fopen(orig,"rb");REQUIRE(f);
    Slot v;
    while(fread(&v,sizeof(Slot),1,f)){
        if((v.tag>>56)>5)continue;
        U i=(v.tag*11400714819323198485ULL)>>40;
        while(dict[i].tag)i=(i+1)&(TICK-1);
        dict[i]=v;entries++;
    }
    REQUIRE(feof(f)&&!fclose(f));
    Stream b;
    REQUIRE(!openstream(&b,paths));
    int n,total=0;
    while((n=readstream(&b))>0){
        for(int j=0;j<n;j++)REQUIRE(!amplify((const Cell**)b.row,j));
        total+=n;
    }
    REQUIRE(n==0);
    f=fopen(dst,"wbx");REQUIRE(f);
    for(int i=0;i<TICK;i++)if(dict[i].tag)REQUIRE(fwrite(dict+i,sizeof(Slot),1,f)==1);
    REQUIRE(!fclose(f));
    free(dict);
    return total;
}
