/* Compute single-center quadrature ingredients, no transitions. */
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define N 8
typedef struct {double r[N],i[N];} C;
#define EACH for(int k=0;k<N;k++)
API void eval(int blocks,const C *in,const int *pairs,int npair,const int *tri,const double *coeff,int nt,const int *sqid,const double *table,double *out){
    for(int b=0;b<blocks;b++){
        const C *x=in+123*b;
        C y[925]={0};
        for(int s=0;s<npair;s++){
            int i=pairs[3*s],j=pairs[3*s+1],m=pairs[3*s+2];
            double a=i==j?1:2;
            EACH {
                y[m].r[k]+=a*(x[i].r[k]*x[j].r[k]-x[i].i[k]*x[j].i[k]);
                y[m].i[k]+=a*(x[i].r[k]*x[j].i[k]+x[i].i[k]*x[j].r[k]);
            }
        }
        double V[N]={0},R[N]={0},G[N]={0},u[N]={0},d[N]={0},p[N]={0};
        for(int m=0;m<925;m++)EACH V[k]+=y[m].r[k]*y[m].r[k]+y[m].i[k]*y[m].i[k];
        for(int i=0;i<123;i++){
            int m=sqid[i];
            EACH{
                double w=x[i].r[k]*x[i].r[k]+x[i].i[k]*x[i].i[k];
                R[k]+=w;
                G[k]+=x[i].r[k]*y[m].r[k]+x[i].i[k]*y[m].i[k];
                d[k]+=(w-table[i+123])*table[i];
                p[k]+=w*table[i+246];
            }
        }
        for(int m=0;m<nt;m++){
            int i=tri[m*3],j=tri[m*3+1],l=tri[m*3+2];
            EACH{
                double v=(x[i].r[k]*x[j].r[k]-x[i].i[k]*x[j].i[k])*x[l].r[k]
                        -(x[i].r[k]*x[j].i[k]+x[i].i[k]*x[j].r[k])*x[l].i[k];
                u[k]+=coeff[m]*v;
            }
        }
        EACH {
            double lin=table[369],z=x[61].r[k];
            double *o=out+N*7*b;
            o[k]=V[k]/24; o[k+N]=R[k]; o[k+2*N]=z;
            o[k+3*N]=z+G[k]/6; o[k+4*N]=u[k]+lin*z;
            o[k+5*N]=d[k]; o[k+6*N]=p[k]+lin;
        }
    }
}
