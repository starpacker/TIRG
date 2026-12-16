KERN void moments(const C* x,const C* y,const C* p,const C* D,const C* F,const C* G,
                  const C* H,const C* J,const C* cx,const C* cy,const int* K,
                  const int* sel,const int* shell,C* out) {
    ROW;LANE;if(i>=55*19)return;
    int c=i/19,r=i%19;
    C val={};
    if(c==0||c==7||c==8||c==9) {
        C pot={},cub={},gg={},hh={},quad={};
        if((c==8||c==9)&&r<=6){
            for(int j=0;j<123;++j){
                double a=K[j]+2.67010586735269;
                quad+=(coeff<2,2>(x,x,j,122-j,r)-coeff<4,4>(y,y,j,122-j,r))*(.00025*(a*a));
            }
        }
        if(c!=8&&(c!=0||r<=4)){
            for(int j=0;j<123;++j) {
                int b=122-j;
                pot+=coeff<4,2>(cx,x,j,b,r)*(1./24);
                if(c!=0){
                    gg+=coeff<4,4>(G,G,j,b,r);
                    hh+=coeff<10,10>(H,H,j,b,r);
                    C q={};
                    for(int k=max(0,r-3);k<=min(r,9);++k) {
                        int l=r-k;
                        C a=cy[(10*j+k)*32+t]*(1./6);
                        if(k<4)a+=G[(4*j+k)*32+t];
                        if(k<2)a=a-x[(2*j+k)*32+t]*(1+K[j]);
                        C e=y[(4*b+l)*32+t];
                        if(l<2)e=e-x[(2*b+l)*32+t];
                        q+=a*e;
                    }
                    cub+=coeff<10,4>(cy,y,j,b,r)*(-1./24)+q*.5;
                }
            }
        }
        val=c==8?quad:pot+cub+(gg-hh)*.00025;
        if(c==9)val=val-quad;
    } else if(c<=6) {
        if(r<=6 && c!=5){
            for(int j=0;j<123;++j) {
                int b=122-j;
                if(c==1)val+=coeff<2,2>(x,x,j,b,r);
                if(c==2)val+=coeff<4,4>(D,D,j,b,r);
                if(c==3)val+=coeff<3,3>(F,F,j,b,r);
                if(c==4)val+=coeff<4,3>(D,F,j,b,r);
                if(c==6){
                    C a={};
                    for(int k=max(0,r-2);k<=min(r,3);++k){
                        int l=(j*4+k)*32+t;
                        a+=(y[l]-p[l])*F[(b*3+r-k)*32+t];
                    }
                    val+=a*.5;
                }
            }
        }
    } else if(c<15) {
        C more={};
        for(int q=0;q<6;++q){
            int j=sel[q],b=122-j;
            if(c==10){
                val+=coeff<4,2>(G,x,j,b,r)*(-.002/6);
                more+=coeff<4,4>(G,G,j,b,r)*(1.e-6/6);
            }
            if(c==11)val+=coeff<3,4>(F,p,j,b,r)*(.002/6);
            if(c==12)val+=coeff<3,3>(F,F,j,b,r)*1.e-6;
            if(c==13) {
                C v={};
                for(int k=max(0,r-3);k<=min(15,r);++k){
                    int l=(4*b+r-k)*32+t;
                    v+=J[(16*q+k)*32+t]*(p[l]+y[l]);
                }
                val+=v*(.001/6);
            }
            if(c==14)val+=coeff<16,3>(J,F,q,b,r)*(1.e-6/6);
        }
        if(c==10){val+=more;if(r==0)val.r+=.002;}
        if(c==12)val=val*(1./6);
    } else if(r<=6) {
        int group=(c-15)/10, sh=(c-15)%10;
        for(int j=0;j<123;++j)if(shell[j]==sh) {
            int b=122-j;
            if(group==0)val+=coeff<2,2>(x,x,j,b,r);
            if(group==1)val+=coeff<4,4>(p,p,j,b,r);
            if(group==2)val+=coeff<4,3>(p,F,j,b,r)*.002;
            if(group==3)val+=coeff<3,3>(F,F,j,b,r)*1.e-6;
        }
    }
    out[i*32+t]=val;
    if(i<123)out[(55*19+i)*32+t]=G[(4*i)*32+t];
}

