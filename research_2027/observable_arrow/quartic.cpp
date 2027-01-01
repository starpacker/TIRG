// Independent noisy M2 observations. No trajectory files. Compile as a shared library.
#include <array>
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <random>
using C=std::complex<double>;
using Field=std::array<C,3>;
constexpr double diffusion=.7, drive=.9, mass=1.1, stiff=2., quartic=.25;
constexpr int count=120000, block=500;
C mean(const Field& x){return (x[0]+x[1]+x[2])/3.;}
Field modes(const Field& x,C c,C d){
    C offset=(c-d)*mean(x);
    return {x[0]*d+offset,x[1]*d+offset,x[2]*d+offset};
}
struct Linear {
    C common,rest;
    explicit Linear(double h):common(std::exp(C(-diffusion,drive)*(mass*h))),
        rest(std::exp(C(-diffusion,drive)*(stiff*h))){}
    Field operator()(const Field& x,const Field& innovation)const{
        auto y=modes(x,common,rest);
        for(int i=0;i<3;i++) y[i]+=innovation[i];
        return y;
    }
};
void onsite(Field& x,double h){
    for (auto& z:x){
        double w=2*diffusion*quartic*std::norm(z)*h;
        double angle=drive/(2*diffusion)*std::log1p(w);
        z*=std::polar(1/std::sqrt(1+w),angle);
    }
}
struct Stream{
    std::mt19937_64 gen;
    std::normal_distribution<double> gaussian;
    explicit Stream(uint64_t seed):gen(seed){}
    double uniform(){return (double(gen()>>12)+.5)/4503599627370496.;}
    Field sample(){
        Field x;
        for(auto& z:x) z=C{gaussian(gen),gaussian(gen)};
        return x;
    }
    Field initial(){
        while(true){
            Field x=modes(sample(),1/std::sqrt(mass),1/std::sqrt(stiff));
            double fourth=0;
            for(auto& z:x) fourth+=std::norm(z)*std::norm(z);
            if(uniform()<std::exp(-quartic*fourth/4)) return x;
        }
    }
};
double noise_sd(double k,double dt){
    return std::sqrt(-std::expm1(-2*diffusion*k*dt)/k);
}
using Levels=std::array<Field,3>;
Levels propagate(const Field& x,double t,Stream& s){
    Levels states{x,x,x};
    if(t==0) return states;
    double dt=t/128;
    Linear L(dt),L2(2*dt),L4(4*dt);
    const double c=noise_sd(mass,dt),r=noise_sd(stiff,dt);
    for(int j=0;j<3;j++) onsite(states[j],dt*(1<<j)*.5);
    for(int n=0;n<32;n++){
        Field big{};
        for(int k=0;k<2;k++){
            Field med{};
            for(int j=0;j<2;j++){
                Field eta=modes(s.sample(),c,r);
                states[0]=L(states[0],eta);
                onsite(states[0],(n==31 && k==1 && j==1)?.5*dt:dt);
                med=L(med,eta);
            }
            states[1]=L2(states[1],med);
            onsite(states[1],(n==31 && k==1)?dt:2*dt);
            big=L2(big,med);
        }
        states[2]=L4(states[2],big);
        onsite(states[2],n==31?2*dt:4*dt);
    }
    return states;
}
// Destination shape (120000,6), t, public group, y, z_128, z_64, z_32.
extern "C" int observe(uint64_t seed,double* out,int threads){
    int S=(std::mt19937_64(seed)()&1)?1:-1;
    #pragma omp parallel for num_threads(threads) schedule(dynamic)
    for(int ib=0;ib<count/block;ib++){
        Stream s(seed*1000+ib+1);
        for(int i=ib*block;i<(ib+1)*block;i++){
            int group=2*(i%2)-1;
            int site=(i>=9600 && i<14400) || i>=80400;
            double t=i<14400?0.:2.7*s.uniform();
            Field x=s.initial();
            Levels z=propagate(x,t,s);
            double* row=out+6*i;
            row[0]=t;
            row[1]=group;
            row[2]=std::real(x[0])+.4*s.gaussian(s.gen);
            double sensor=.4*s.gaussian(s.gen);
            for(int k=0;k<3;k++)
                row[3+k]=std::sqrt(.75)*std::real(z[k][site])
                    +.5*(S*group)*std::imag(z[k][site])+sensor;
        }
    }
    return S;
}
