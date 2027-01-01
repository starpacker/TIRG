// Audit the two subflows directly, independently of dissipation inversion.
#include "quartic.cpp"
#include <cassert>
#include <iostream>
Field force(const Field& x){
    Field y;
    for(int i=0;i<3;i++) y[i]=C(-.7,.9)*(1.7*x[i]-.3*(x[(i+1)%3]+x[(i+2)%3])
                                         +.25*std::norm(x[i])*x[i]);
    return y;
}
double distance(const Field& x,const Field& y){
    double m=0.;
    for(int i=0;i<3;i++) m=std::max(m,std::abs(x[i]-y[i]));
    return m;
}
int main(){
    Stream rng(881);
    for(int i=0;i<50;i++){
        auto x=rng.sample(),y=x,z=x;
        onsite(y,.11);
        onsite(y,.07);
        onsite(z,.18);
        assert(distance(y,z)<1.e-13);
        Field zero{};
        assert(distance(Linear(.16)(x,zero),
                        Linear(.08)(Linear(.08)(x,zero),zero))<1.e-13);
        auto flow=[&](double h){
            auto v=x;
            onsite(v,.5*h);
            v=Linear(h)(v,zero);
            onsite(v,.5*h);
            return v;
        };
        auto right=flow(1.e-5),left=flow(-1.e-5);
        for(int j=0;j<3;j++) right[j]=(right[j]-left[j])/2.e-5;
        assert(distance(right,force(x))<1.e-6);
        for(double k:{1.1,2.}){
            double q=noise_sd(k,.07),big=noise_sd(k,.14);
            assert(std::abs(q*q*(1+std::exp(-1.4*k*.07))-big*big)<1.e-14);
            assert(std::abs(q*q+std::exp(-1.4*k*.07)/k-1/k)<1.e-14);
        }
        auto st=propagate(x,0.,rng);
        for(auto& v:st) assert(distance(v,x)==0.);
    }
    // Check an exact static expectation against the independent quadrature.
    const int n=100000;
    double r=0.,a=0.,b=0.;
    for(int i=0;i<n;i++){
        auto x=rng.initial();
        r+=std::norm(x[0])/2.;
        a+=std::real(std::conj(x[0])*x[1]);
        b+=std::imag(std::conj(x[0])*x[1]);
    }
    assert(std::abs(r/n-.487570442992)<.008 && a/n>0. && std::abs(b/n)<.01);
    std::cout<<"PASS: onsite, Fourier OU, force, nested innovations, static sampling "<<r/n<<"\n";
}
