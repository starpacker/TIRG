// No independent resets between windows. Fine and coarse chains share innovations only.
#include "ring.cpp"

using Model = Ring<9>;
using State = Model::Field;
void advance(const Model& model, State& f, State& c, double t, Stream& s){
    if(t==0.) return;
    const double dt=t/64;
    Model::Linear A(model,dt),B(model,2*dt);
    model.onsite(f,.5*dt);
    model.onsite(c,dt);
    for(int j=0;j<32;j++){
        State eta=Model::real_map(Model::gaussian(s),A.noise);
        State xi=Model::real_map(Model::gaussian(s),A.noise);
        f=A.apply(f,eta);
        model.onsite(f,dt);
        f=A.apply(f,xi);
        model.onsite(f,j==31?.5*dt:dt);
        c=B.apply(c,A.apply(eta,xi));
        model.onsite(c,j==31?dt:2*dt);
    }
}

int window_type(int j){
    int v=j%200;
    int a=std::min(v,199-v);
    return a<8?0:a<11?1:a<12?2:a<65?3:a<97?4:5;
}

extern "C" void movie(const double* params,uint64_t seed,int S,double* out){
    Model model({params[0],params[1],params[2],params[3],params[4]});
    Stream s(seed);
    State f=model.initial(s),c=f;
    advance(model,f,c,.25,s);
    for(int j=0;j<batch_size;j++){
        const int type=window_type(j);
        const int r=type%3;
        const double t=type<3?0.:2.7*s.uniform();
        auto probe=[&](const State& x,bool first_axis){
            return first_axis?x.x[0]:std::sqrt(.75)*x.x[r]+.5*S*x.y[r];
        };
        const bool first=(j%2==0);
        double* row=out+5*j;
        row[0]=t;
        const double noise1=.4*s.normal(s.gen);
        row[1]=probe(f,first)+noise1;
        row[3]=probe(c,first)+noise1;
        advance(model,f,c,t,s);
        const double noise2=.4*s.normal(s.gen);
        row[2]=probe(f,!first)+noise2;
        row[4]=probe(c,!first)+noise2;
        advance(model,f,c,j==batch_size-1?.25:.5,s);
    }
}
