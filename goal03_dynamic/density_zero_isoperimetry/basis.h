/* Upper integral of the positive part squared of a polynomial on [0,+infinity).
   The two measures here are N(.824, 1/2.974) on sign*u. */
#ifndef TIRG_BASIS
#define TIRG_BASIS
enum {degree=10, LZ=11, SUB=512};
typedef struct {
    double mass[2][SUB],tail[2];
} Quadrature;
static const int chooseD[LZ]={1,10,45,120,210,252,210,120,45,10,1};
static double piece(const double*b,const double*mass,int size){
    double top=b[0];
    for(int j=1;j<LZ;j++)top=fmax(top,b[j]);
    if(top<=0.)return 0.;
    if(size==1)return sq(top)*mass[0];
    double left[LZ],right[LZ],t[LZ];
    memcpy(t,b,sizeof(t));left[0]=t[0];right[degree]=t[degree];
    for(int j=1;j<LZ;j++){
        REP(i,LZ-j)t[i]=.5*(t[i]+t[i+1]);
        left[j]=t[0];right[degree-j]=t[degree-j];
    }
    return piece(left,mass,size/2)+piece(right,mass+size/2,size/2);
}
static double integrate(const Quadrature*J,int sign,const double*c){
    double b[LZ]={0},comb[LZ]={1.},a[LZ]={0},top=0.,w=1.;
    REP(i,LZ){
        a[i]=(c[i]+(fabs(c[i])+1.)*1e-10)*w/chooseD[i];
        top+=fmax(0.,a[i])*chooseD[i];
        double t=0.;
        for(int j=0;j<=i;j++)t+=comb[j]*a[j];
        b[i]=t;
        w*=8.;
        for(int j=i+1;j>0&&j<LZ;j--)comb[j]+=comb[j-1];
    }
    int id=sign>0?0:1;
    return (piece(b,J->mass[id],SUB)+sq(top)*J->tail[id])*(1.+1e-9)+1e-24;
}
#endif
