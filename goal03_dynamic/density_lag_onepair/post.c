/* Ordered pure births on D4, sorted into the same output as the 6-to-6 term. */
API int post6(Tab*out,int n,int d,const U*ids,const double*X,double lin,U*events){
    if(d<4||d>6)return -1;
    for(int i=0;i<n;i++){
        B h[6];unpack(ids[i],h,d);
        const double*v=X+(U)i*dim;
        if(d==6){
            if(emit(out,ids[i],6*lin,v))return -2;
            (*events)++;continue;
        }
        for(int j=0;j<d;j++){
            int x=h[j];
            B R[6];
            for(int k=0,t=0;k<d;k++)if(k!=j)R[t++]=h[k];
            for(int u=0;u<(d==4?123:1);u++){
                int p=O+code[x];
                if(d==4){R[3]=u;p-=code[u];}
                if(p<0||p>=SPAN)return -3;
                for(int a=0;a<size[p];a++){
                    int y=pair[p][a][0],z=pair[p][a][1];
                    R[4]=y;R[5]=z;
                    double b=d==4?-1./6.:-.412+.01*(1/var[y]+1/var[z]-1/var[x]-2.974);
                    if(emit(out,canonical(R,6),(y==z?1:2)*b,v))return -4;
                    (*events)++;
                }
            }
        }
    }
    return 0;
}
