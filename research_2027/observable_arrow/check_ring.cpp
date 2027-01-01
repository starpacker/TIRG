// Independent audit of the propagator, Gibbs initialization, and stream schedule.
#include "movie.cpp"
#include <cassert>
#include <iostream>

template<int N> void check(Param p,double target){
    using R=Ring<N>;
    R model(p);
    using Field=typename R::Field;
    using Linear=typename R::Linear;
    Stream rng(710934+N);
    Field zero;
    auto x=R::gaussian(rng);
    auto flow=[&](double h){
        auto z=x;
        model.onsite(z,.5*h);
        z=Linear(model,h).apply(z,zero);
        model.onsite(z,.5*h);
        return z;
    };
    auto right=flow(1.e-6),left=flow(-1.e-6);
    // Direct nearest-neighbour drift at all sites.
    for(int j=0;j<N;j++){
        double a=p.mass+2*p.coupling+p.quartic*(x.x[j]*x.x[j]+x.y[j]*x.y[j]);
        double u=a*x.x[j]-p.coupling*(x.x[(j+1)%N]+x.x[(j+N-1)%N]);
        double v=a*x.y[j]-p.coupling*(x.y[(j+1)%N]+x.y[(j+N-1)%N]);
        assert(std::abs((right.x[j]-left.x[j])/2.e-6+p.D*u+p.b*v)<2.e-7);
        assert(std::abs((right.y[j]-left.y[j])/2.e-6+p.D*v-p.b*u)<2.e-7);
    }
    Linear A(model,.03),B(model,.06);
    auto mat=A.apply(A.apply(x,zero),zero);
    auto ref=B.apply(x,zero);
    for(int j=0;j<N;j++){
        assert(std::hypot(mat.x[j]-ref.x[j],mat.y[j]-ref.y[j])<2.e-12);
    }
    // Compare the full two-step noise covariance against the coarse one.
    double err[2*N][2*N]{};
    for(int k=0;k<2*N;k++){
        Field q;
        (k<N?q.x:q.y)[k%N]=1.;
        auto a=R::real_map(q,A.noise);
        auto v=A.apply(a,zero);
        auto b=R::real_map(q,B.noise);
        auto get=[](const Field& y,int j){return (j<N?y.x:y.y)[j%N];};
        for(int j=0;j<2*N;j++)
            for(int l=0;l<2*N;l++)
                err[j][l]+=get(a,j)*get(a,l)+get(v,j)*get(v,l)-get(b,j)*get(b,l);
    }
    for(auto& row:err) for(double x:row) assert(std::abs(x)<1.e-12);
    double avg=0.;
    const int runs=12000;
    for(int rep=0;rep<runs;rep++){
        auto sample=model.initial(rng);
        for(int i=0;i<N;i++)
            avg+=sample.x[i]*sample.x[i]+sample.y[i]*sample.y[i];
    }
    avg/=runs*N;
    assert(std::abs(avg-target)<.025);
    std::cout<<"N="<<N<<" static radial second moment "<<avg<<" vs "<<target<<"\n";
}

int main(){
    Param p{1.1,.3,.25,.7,.9};
    check<5>(p,.9705273274124);
    check<9>(p,.9704315449559);
    check<17>(p,.9704315052880);
    check<33>(p,.9704315052880);
    Model m(p);
    State f,c,x;
    Stream s(9),r(9);
    x=Model::gaussian(s);
    f=c=Model::gaussian(r);
    State af,ac;
    m.step(x,af,ac,1.25,s);
    advance(m,f,c,1.25,r);
    for(int j=0;j<9;j++){
        assert(std::hypot(f.x[j]-af.x[j],f.y[j]-af.y[j])<1.e-12);
        assert(std::hypot(c.x[j]-ac.x[j],c.y[j]-ac.y[j])<1.e-12);
    }
    for(int i=0;i<batch_size;i++) assert(window_type(i)==window_type(batch_size-1-i));
    std::cout<<"PASS: physical drift, innovations, exact starts and movie schedule\n";
}
