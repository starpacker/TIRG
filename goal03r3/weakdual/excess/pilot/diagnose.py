import numpy as np
def test(D=.45,hcap=1.48,t=6.5):
    k=45**.25
    beta=.999935
    s=0
    for y in np.arange(.02,4.31,.02):
        x=np.arange(.01,y,.01)[:,None]
        h=np.linspace(.01,hcap,51)[None,:]
        y2=y*y;y4=y**4
        d=h*h
        a=np.sqrt(np.maximum(x*x-d,0))
        z=np.minimum(k*a,y+7**.25*h)
        r=np.sqrt(np.maximum(y4-x**4,0))
        b=x**2*d+r*np.sqrt(6)*d
        z4=np.minimum(z**4,y4-4*x*x*d+6*b+3*d**2+4*(r+np.sqrt(6)*d)*np.sqrt(np.maximum(0,b-d*d)))
        C=k*y**3/6
        V=z4+12*a*a*d+6*d*d
        Cb=np.sqrt((k*z4**.75/6+d*a)**2+(x*x*h)**2)
        e=(C+Cb+15)**2/4000
        w=np.exp(.3*x*x-y4/24)
        m=y*(.999+k*.082**2/2)+.001*k*(7.5+C)
        var=.002*(122*1.0001**2+1.1**2)
        Y=(m**4+6*var*m*m+3*var**2)**.25+t*np.sqrt(.002)*1.1*k
        Cy=k*Y**3/6
        dc=D+(Cb**2+Cy**2)/4000
        p=beta*np.exp(-dc)
        d=np.maximum(np.log(10),-dc*p+(1-p)*np.log((1-p)/.000065))
        L=np.minimum(26.5,np.log(48)+np.maximum(V-y4,0)/24)
        init=12*(L-1)+.125+.13*np.maximum(L**2,7.4**2)
        full=np.where(h<=x,13.76+w*(init+16*(9*(e+1.114*d)+1.7*(e*e+1.114*(2*e+d)*d))),0)
        i,j=np.unravel_index(np.argmax(full),full.shape)
        if full[i,j]>s:s=full[i,j];best=(y,x[i,0],h[0,j],w[i,0],C,Cb[i,j],Cy,dc[i,j],d[i,j],L[i,j],e[i,j],init[i,j])
    print(D,hcap,s,*np.round(best,4))
if __name__=='__main__':
    for D in (.3,.4,.45,.5):
        for h in (1.32,1.40,1.45,1.50):test(D,h)
