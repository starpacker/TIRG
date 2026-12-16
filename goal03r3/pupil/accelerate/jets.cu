// Per-tile input and work storage [row][degree][lane]. One fixed 32-lane group.
// Full complex extension, reversal always by indices. No real-part projection.
#define DEV __device__ __forceinline__
#define KERN extern "C" __global__
#define LANE int t=threadIdx.x & 31
#define ROW int i=(blockIdx.x*blockDim.x+threadIdx.x)/32
#define EACH(I,N) _Pragma("unroll") for(int I=0;I<N;++I)
struct alignas(16) C {
    double r,i;
    DEV C operator+(C b)const{return {r+b.r,i+b.i};}
    DEV C operator-(C b)const{return {r-b.r,i-b.i};}
    DEV C operator*(double s)const{return {r*s,i*s};}
    DEV C operator*(C b)const{return {r*b.r-i*b.i,r*b.i+i*b.r};}
    DEV C& operator+=(C b){r+=b.r;i+=b.i;return *this;}
};
template<int n> struct P {
    C x[n];
    DEV P& operator+=(const P& b){EACH(k,n)x[k]+=b.x[k];return *this;}
    DEV P operator*(double s)const{P a;EACH(k,n)a.x[k]=x[k]*s;return a;}
    template<int d> DEV P<(n>d?n:d)> operator+(const P<d>& v) const {
        P<(n>d?n:d)> a={};
        EACH(k,n)a.x[k]=x[k];
        EACH(k,d)a.x[k]+=v.x[k];
        return a;
    }
    template<int d> DEV auto operator-(const P<d>& v) const{return *this+v*(-1.);}
    template<int d> DEV P<n+d-1> operator*(const P<d>& v) const {
        P<n+d-1> a={};
        EACH(i,n)EACH(j,d)a.x[i+j]+=x[i]*v.x[j];
        return a;
    }
    DEV void emit(C* dst,int k,int step=0) const {
        LANE;
        EACH(j,n)dst[(k*(step?step:n)+j)*32+t]=x[j];
    }
};
template<int n> DEV P<n> get(const C* a,int i){
    LANE;P<n> z; EACH(j,n)z.x[j]=a[(i*n+j)*32+t];return z;
}
template<int n,int m> DEV C coeff(const C* x,const C* y,int i,int j,int d){
    C z={};LANE;
    for(int k=max(0,d-m+1);k<=min(n-1,d);++k)
        z+=x[(n*i+k)*32+t]*y[(m*j+d-k)*32+t];
    return z;
}
KERN void xs(const C *x,const int4 *tab,const int *cut,C* sq,C* F) {
    ROW; if(i>=925)return;
    P<3> a={},b={};
    int f=-1;
    for(int j=cut[i];j<cut[i+1];++j){
        int4 u=tab[j];
        auto v=get<2>(x,u.x)*get<2>(x,u.y)*(u.x==u.y?1.:2.);
        a+=v;
        if(u.z>=0){ f=u.z;b+=v*(.01*u.w); }
    }
    a.emit(sq,i);
    if(f>=0)b.emit(F,f);
}
KERN void gx(const C* x,const C* sq,const C* F,const int* ll,const int* K,const double* a,
             C* G,C* D,C* m,C* p,C* y,C* cube) {
    ROW;
    if(i==123){P<4> one={};one.x[0].r=1.;one.emit(m,i);one.emit(y,i);}
    if(i>=123)return;
    P<4> q={};
    for(int j=0;j<123;++j) q+=get<3>(sq,ll[123*i+j])*get<2>(x,j);
    auto w=get<2>(x,i);
    auto g=q*(1./6)+w*(1+K[i]);
    auto d=w*(1000*(1-a[i]))-g;
    auto r=w-g*.001;
    auto v=r+get<2>(x,123+i)*sqrt(.002)+get<3>(F,i)*get<2>(x,247)*(.001*sqrt(8.));
    q.emit(cube,i);g.emit(G,i);d.emit(D,i);r.emit(p,i);v.emit(y,i);(r*(1/a[i])).emit(m,i);
}
KERN void ys(const C* x,const C* y,const int4* tab,const int* cut,C* sq,C* ds) {
    ROW; if(i>=925)return;
    P<7> a={},b={};
    for(int j=cut[i];j<cut[i+1];++j){
        int4 u=tab[j];
        auto v=get<4>(y,u.x),w=get<4>(y,u.y);
        double f=u.x==u.y?1.:2.;
        a+=v*w*f;
        b+=(v-get<2>(x,u.x))*(w-get<2>(x,u.y))*f;
    }
    a.emit(sq,i);b.emit(ds,i);
}
KERN void hy(const C* y,const C* sq,const int* ll,const int* K,C* H,C* cube) {
    ROW;if(i>=123)return;
    P<10> q={};
    for(int j=0;j<123;++j) q+=get<7>(sq,ll[123*i+j])*get<4>(y,j);
    q.emit(cube,i);
    (q*(1./6)+get<4>(y,i)*(1+K[i])).emit(H,i);
}
KERN void jj(const C* x,const C* y,const C* H,const C* sq,const C* ds,
             const int* ll,const int* shell,C* J) {
    ROW; LANE; if(i>=96)return;
    int d=i%16,w=shell[i/16];
    C v={};
    for(int j=0;j<123;++j) {
        int k=ll[123*w+j];
        C c={};
        for(int r=max(0,d-3);r<=min(d,6);++r) {
            int l=d-r;
            C m=y[(j*4+l)*32+t]*2.;
            if(l<2)m+=x[(j*2+l)*32+t];
            c+=ds[(k*7+r)*32+t]*m;
        }
        v+=c*(1./6)-coeff<7,10>(sq,H,k,j,d)*.0005;
    }
    if(d<10)v+=H[(w*10+d)*32+t]*(-.010);
    J[i*32+t]=v;
}
KERN void pairs(const C* x,const C* y,const C* m,const C* F,const double* a,const int2* ix,int count,
                C* xx,C* yy,C* mm,C* ff) {
    ROW; if(i>=count)return;
    int2 ij=ix[i];int l=ij.x,j=ij.y;
    auto X=get<2>(x,l), Z=get<2>(x,j);
    auto Y=get<4>(y,l), W=get<4>(y,j);
    auto A=get<4>(m,l), B=get<4>(m,j);
    if(l==123){X={};X.x[0].r=1.;}
    if(j==123){Z={};Z.x[0].r=1.;}
    (X*Z).emit(xx,i);
    (Y*W).emit(yy,i);
    (A*B).emit(mm,i);
    (get<3>(F,l)*B*(l==123?1.:1/a[l])+A*get<3>(F,j)*(j==123?1.:1/a[j])).emit(ff,i);
}
KERN void orbit(const C* xx,const C* yy,const C* mm,const C* ff,const int2* ix,const int* cuts,int n,C* out) {
    ROW;if(i>=n*4)return;
    int part=i/n,k=i%n;
    int start=cuts[k],end=cuts[k+1];double f=1./(end-start);
    if(part==3) {
        P<12> v={};
        for(int l=start;l<end;++l){
            int2 u=ix[l];
            v+=get<6>(ff,u.x)*get<7>(mm,u.y)+get<7>(mm,u.x)*get<6>(ff,u.y);
        }
        (v*f).emit(out+31*32,k,43);
    } else if(part==0) {
        P<5> b={};
        for(int l=start;l<end;++l){
            int2 u=ix[l]; b+=get<3>(xx,u.x)*get<3>(xx,u.y);
        }
        (b*f).emit(out,k,43);
    } else {
        P<13> v={};P<5>b={};
        const C* q=part==1?yy:mm;
        for(int l=start;l<end;++l){
            int2 u=ix[l];
            v+=get<7>(q,u.x)*get<7>(q,u.y);
            b+=get<3>(xx,u.x)*get<3>(xx,u.y);
        }
        ((v-b)*f).emit(out+(part==1?5:18)*32,k,43);
    }
}

