/* Read-only single-threaded instrumentation of the new (unmodified) evaluator. */
#include "../density_mh_gate/space.h"
#include "../density_mh_gate/conditions.h"
#include "../density_mh_gate/test.h"
static double raw[10],gc_values[7],seen[2][117][117],columns[2][8][117];
static int arm_seen;
static int tap(const double *x,double *y){
    for(int i=0;i<10;i++)raw[i]=x[i];
    int ok=gc_box(x,y);
    if(ok)memcpy(gc_values,y,sizeof(gc_values));
    return ok;
}
static int probe(double *M,double *F,double *V,double *O){
    memcpy(seen[arm_seen],M,sizeof(seen[0]));
    memcpy(columns[arm_seen],V,sizeof(columns[0]));
    arm_seen=(arm_seen+1)%2;
    return gc_test(M,F,V,O);
}
#define gc_box tap
#define gc_test probe
#include "../density_mh_gate/price.c"
#undef gc_box
#undef gc_test
PUB int eval_one(const Plan *p,const double*x,int arm,const double*W,double k,double cr,
                 double sw,double rho,double *out,int *ok,const double *grid,int len,
                 double *mat0,double *vec){
    ThreadWS *ws=calloc(1,sizeof(ThreadWS)); if(!ws)return 0;
    int ret=1;
    for(int i=0;i<len;i++){
        double wt,o[12]={0};
        int idx[]={-1,-1};
        arm_seen=0;
        if(!build_point_ts(p,x,0,W,k,cr,sw,rho,grid+i,1,&wt,idx,ws,o)){ret=0;break;}
        ok[i]=(idx[arm]==0);
        out[0]=wt;memcpy(out+1,gc_values,sizeof(gc_values));out[8]=o[8+arm];
        if(i==0){
            for(int j=0;j<117;j++)for(int l=0;l<=j;l++)
                mat0[j*117+l]=mat0[l*117+j]=(j==l?grid[i]:0)-seen[arm][j][l];
            memcpy(vec,columns[arm],sizeof(columns[0]));
        }
    }
    free(ws);return ret;
}
PUB void copy10(double *out){memcpy(out,raw,sizeof(raw));}
PUB void matrix(const Plan *p,const double*x,double *f,Map T){
    synth(p,x,f);
    Field y;
    ALL(i)y[i]=f[i]*f[i];
    mult(p,y,T);
}
