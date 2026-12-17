// One observation-free auxiliary Gaussian integral per lane.
// BlockIdx.y selects the slice. The second pair of moments is evaluated at
// inflated auxiliary noise. No accept flags, path state, or Markov updates.
#define DEV __device__ __forceinline__
#define KERN extern "C" __global__
#define BEGIN(N) int i=(blockIdx.x*blockDim.x+threadIdx.x)/32; if(i>=N)return; int t=threadIdx.x&31, p=blockIdx.y
struct alignas(16) C {
    double r,s;
    DEV C operator+(C b)const{return {r+b.r,s+b.s};}
    DEV C operator-(C b)const{return {r-b.r,s-b.s};}
    DEV C operator*(double a)const{return {r*a,s*a};}
    DEV C operator*(C b)const{return {r*b.r-s*b.s,r*b.s+s*b.r};}
    DEV C bar()const{return {r,-s};}
    DEV double sq()const{return r*r+s*s;}
    DEV double dot(C b)const{return r*b.r+s*b.s;}
    DEV C& operator+=(C b){r+=b.r;s+=b.s;return *this;}
};
#define val(a,i) (a)[(i)*32+t]
#define slice(a,n) a+=p*(n)*32
KERN void square(const C *x,const int *K,const int4* tab,const int *ptr,C *sq,C *sl,C *f,C *g) {
    BEGIN(415);
    slice(x,123); slice(sq,829);slice(sl,829);slice(f,62);slice(g,62);
    C a={},b={},c={},d={};int k=-1;
    for(int j=ptr[i];j<ptr[i+1];++j){
        int4 q=tab[j];k=q.z;
        C v=(val(x,q.x)*val(x,q.y))*(q.x==q.y?1.:2.);
        a+=v;
        if(k>=0)c+=v*(.01*q.w);
        if(K[q.x]!=45 && K[q.y]!=45) {
            b+=v;if(k>=0)d+=v*(.01*q.w);
        }
    }
    val(sq,i)=a; val(sl,i)=b;
    if(i!=414){val(sq,828-i)=a.bar();val(sl,828-i)=b.bar();}
    if(k>=0){
        if(k==61){c.s=0;d=c;} else if(K[k]==45)d={0,0};
        val(f,k)=c;val(g,k)=d;
    }
}
KERN void gradient(const C *x,const int *K,const int* ll,const C *sq,const C *sl,C *a,C *b) {
    BEGIN(62);
    slice(x,123);slice(sq,829);slice(sl,829);slice(a,62);slice(b,62);
    C v={},w={};
    bool h=K[i]==45;
    double total=0;
    for(int k=0;k<123;k++){
        int m=ll[i*123+k];C u=val(x,k);
        v+=u*val(sq,m);
        if(!h && K[k]!=45)w+=u*val(sl,m);
        if(h && (i==k || 122-i==k)) w+=u*val(sl,m)*3.;
        if(K[k]==45)total+=u.sq();
    }
    // Full projection of y_no45 * sum_i H_i^2 includes terms at +/-2k.
    w+=val(x,i)*(3.*total);
    for(int k=0;k<123;k++){
        int j=ll[62*123+i*123+k];
        if(j>=0 && ((!h && K[k]!=45) || (h && (i==k || k==122-i))))w+=val(x,k)*(val(x,j)*val(x,j))*3.;
    }
    val(a,i)=v*(1./6);
    val(b,i)=w*(1./6)-val(x,i)*(h?val(x,i).sq():0.);
}
KERN void inflate(const C* x,const C *xi,const int *K,const C* a,const C* f,const C* g,C* y,double* mult){
    BEGIN(1);
    slice(x,123);slice(xi,123);slice(a,62);slice(f,62);slice(g,62);slice(y,123);slice(mult,3);
    double r=0,s=0,lr=0;
    for(int j=0;j<62;j++){
        double c=j==61?1.:2.;
        r+=c*val(f,j).sq();s+=c*val(g,j).sq();
    }
    r=1/sqrt(fmax(1.,r/56.25));s=1/sqrt(fmax(1.,s/56.25));
    for(int j=0;j<62;j++){
        double scale=j==61?1.1:1.0001;
        lr+=(j==61?.5:1.)*val(xi,j).sq()*(1.-scale*scale);
        C u=val(x,j)*(1.-.001*(K[j]+1))+(val(f,j)*r-val(a,j))*.001+val(xi,j)*(sqrt(.002)*scale);
        if(j==61)u.s=0;
        val(y,j)=u; val(y,122-j)=u.bar();
    }
    val(mult,0)=r; val(mult,1)=s;val(mult,2)=lr;
}
KERN void gate(const C *x,const C *y,const int *K,const C *a,const C *b,const C *ay,const C *by,
               const C *f,const C *g,const double *mult,double *out){
    BEGIN(1);
    slice(x,123);slice(y,123);slice(a,62);slice(b,62);slice(ay,62);slice(by,62);
    slice(f,62);slice(g,62);slice(mult,3);slice(out,8);
    double r=val(mult,0),s=val(mult,1);
    double X=0,U=0,V=0,A=0,B=0,E=0;
    for(int j=0;j<62;j++){
        C u=val(x,j),v=val(y,j),l=val(a,j),m=val(b,j),h=val(ay,j),k=val(by,j);
        double c=j==61?1.:2.,q=1.+K[j];
        X+=c*u.sq();U+=c*.25*u.dot(l);V+=c*.25*u.dot(m);
        A+=c*(.25*(u.dot(l)-v.dot(h))+.5*(v-u).dot(l+h)+.00025*((u*q+l).sq()-(v*q+h).sq()));
        B+=c*(.25*(u.dot(m)-v.dot(k))+.5*(v-u).dot(m+k)+.00025*((u*q+m).sq()-(v*q+k).sq()));
        E+=c*.00025*(m-l+val(f,j)*r-val(g,j)*s).sq();
    }
    val(out,0)=.3*X-U; val(out,1)=V-U;val(out,2)=E;val(out,3)=val(mult,2);val(out,4)=A;val(out,5)=B;
}
KERN void pol(const C *x,const int4 *trip,int n,double *prod) {
    BEGIN(n);
    slice(x,123);slice(prod,n);
    int4 q=trip[i];
    val(prod,i)=(val(x,q.x)*val(x,q.y)*val(x,q.z)).r;
}
KERN void price(const C *x,const double *prod,int n,const double *coef,const double *D,const double *Q,
                const double *L,const double *Z,double* density) {
    BEGIN(17);
    slice(x,123);slice(prod,n);slice(density,17);
    double u=0,d=0;
    for(int j=0;j<n;j++)u+=val(prod,j)*coef[i*n+j];
    int r=min(15,i);
    u+=L[r]*val(x,61).r;
    if(i<16)for(int j=0;j<123;j++)d+=(val(x,j).sq()-1./Q[j])*D[i*123+j];
    double z=Z[r],v=u*u;
    val(density,i)=1+u+(v-z)/2+(u*v-3*z*u)/6+(v*v-6*z*v+3*z*z)/24+d;
}
