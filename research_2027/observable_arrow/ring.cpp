// Circulant OU / onsite quartic splitting on a one-dimensional periodic ring.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <random>

constexpr double pi=3.14159265358979323846;
constexpr int batch_size=120000, block_size=250;
struct Param {double mass, coupling, quartic, D, b;};
struct Stream {
    std::mt19937_64 gen;
    std::normal_distribution<double> normal;
    explicit Stream(uint64_t seed):gen(seed){}
    double uniform(){return (double(gen()>>12)+.5)/4503599627370496.;}
};
template<int N>
struct Ring {
    static constexpr int H=(N+1)/2;
    using Vec=std::array<double,N>;
    using Kernel=std::array<double,2*N>;
    struct Field {Vec x{},y{};};
    Param p;
    double cs[H][N],ev[H];
    Kernel root;
    explicit Ring(Param param):p(param){
        double mult[H];
        for(int k=0;k<H;k++){
            ev[k]=p.mass+2*p.coupling*(1-std::cos(2*pi*k/N));
            for(int r=0;r<N;r++) cs[k][r]=(k?2.:1.)/N*std::cos(2*pi*k*r/N);
            mult[k]=1/std::sqrt(ev[k]+p.quartic);
        }
        root=kernel(mult);
    }
    Kernel kernel(const double* mult) const{
        Kernel a{};
        for(int k=0;k<H;k++)
            for(int r=0;r<N;r++) a[r]+=cs[k][r]*mult[k];
        for(int r=0;r<N;r++) a[r+N]=a[r];
        return a;
    }
    static Field real_map(const Field& z,const Kernel& a){
        Field out;
        for(int j=0;j<N;j++){
            const double *w=&a[N-j];
            for(int i=0;i<N;i++){
                out.x[i]+=z.x[j]*w[i];
                out.y[i]+=z.y[j]*w[i];
            }
        }
        return out;
    }
    struct Linear {
        Kernel a,b,noise;
        Linear(const Ring& ring,double dt){
            double re[H],im[H],sd[H];
            for(int k=0;k<H;k++){
                double e=ring.ev[k],w=ring.p.b*dt*e,r=std::exp(-ring.p.D*dt*e);
                re[k]=r*std::cos(w);
                im[k]=r*std::sin(w);
                sd[k]=std::sqrt(-std::expm1(-2*ring.p.D*dt*e)/e);
            }
            a=ring.kernel(re);
            b=ring.kernel(im);
            noise=ring.kernel(sd);
        }
        Field apply(const Field& z,const Field& eta) const {
            Field out=eta;
            for(int j=0;j<N;j++){
                const double *re=&a[N-j], *im=&b[N-j];
                for(int i=0;i<N;i++){
                    out.x[i]+=re[i]*z.x[j]-im[i]*z.y[j];
                    out.y[i]+=re[i]*z.y[j]+im[i]*z.x[j];
                }
            }
            return out;
        }
    };
    static Field gaussian(Stream& s){
        Field z;
        for(int i=0;i<N;i++){
            z.x[i]=s.normal(s.gen);
            z.y[i]=s.normal(s.gen);
        }
        return z;
    }
    Field initial(Stream& s) const {
        for(;;){
            auto z=real_map(gaussian(s),root);
            double v=0.;
            for(int i=0;i<N;i++){
                double q=z.x[i]*z.x[i]+z.y[i]*z.y[i]-1.;
                v+=q*q;
            }
            if(s.uniform()<std::exp(-.25*p.quartic*v)) return z;
        }
    }
    void onsite(Field& z,double h)const{
        for(int i=0;i<N;i++){
            double x=z.x[i],y=z.y[i],w=2*p.D*p.quartic*(x*x+y*y)*h;
            double r=1/std::sqrt(1+w),phi=p.b/(2*p.D)*std::log1p(w);
            double a=r*std::cos(phi),b=r*std::sin(phi);
            z.x[i]=a*x-b*y;
            z.y[i]=b*x+a*y;
        }
    }
    void step(const Field& x,Field& f,Field& c,double t,Stream& s)const{
        f=x;c=x;
        if(t==0) return;
        double dt=t/64;
        Linear A(*this,dt),B(*this,2*dt);
        onsite(f,.5*dt);
        onsite(c,dt);
        for(int j=0;j<32;j++){
            Field eta=real_map(gaussian(s),A.noise);
            Field xi=real_map(gaussian(s),A.noise);
            f=A.apply(f,eta);
            onsite(f,dt);
            f=A.apply(f,xi);
            onsite(f,j==31?.5*dt:dt);
            c=B.apply(c,A.apply(eta,xi));
            onsite(c,j==31?dt:2*dt);
        }
    }
    // Output to the optical stage: t, public channel, and both raw readings at two resolutions.
    void batch(uint64_t seed,int S,int T,int threads,double* out) const {
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for(int ib=0;ib<batch_size/block_size;ib++){
            Stream rng(seed*1000+ib+1);
            for(int i=ib*block_size;i<(ib+1)*block_size;i++){
                double d=2*(i%2)-1;
                int r=i<9600?0:i<13200?1:i<14400?2:i<78000?0:i<116400?1:2;
                double t=i<14400?0.:2.7*rng.uniform();
                auto x=initial(rng);
                Field f,c;
                step(x,f,c,t,rng);
                double eps=.4*rng.normal(rng.gen),zeta=.4*rng.normal(rng.gen);
                auto read=[&](const Field& end,double *buf){
                    const auto& first=T==1?x:end;
                    const auto& second=T==1?end:x;
                    buf[0]=first.x[0]+eps;
                    buf[1]=std::sqrt(.75)*second.x[r]+.5*d*S*second.y[r]+zeta;
                };
                double* buf=out+6*i;
                buf[0]=t;buf[1]=d;
                read(f,buf+2);
                read(c,buf+4);
            }
        }
    }
};
extern "C" int simulate_ring(int n,const double *params,uint64_t seed,int S,int T,int threads,double* out){
    Param p{params[0],params[1],params[2],params[3],params[4]};
    if(p.mass<=0||p.coupling<0||p.quartic<0||p.D<=0||threads<1||S*S!=1||T*T!=1) return 1;
    switch(n){
        case 5: Ring<5>(p).batch(seed,S,T,threads,out); break;
        case 9: Ring<9>(p).batch(seed,S,T,threads,out); break;
        case 17: Ring<17>(p).batch(seed,S,T,threads,out); break;
        case 33: Ring<33>(p).batch(seed,S,T,threads,out); break;
        default:return 2;
    }
    return 0;
}
