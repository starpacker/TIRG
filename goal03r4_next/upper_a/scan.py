from probe import *
def stats(data):
    W,A,m,v,o,w,opp=data
    fm=np.abs(o/v)
    a=.655*A-.17*w;j=-.17*(opp-m*w)
    print("N",len(A))
    for name,value in locals().copy().items():
        if type(value)==np.ndarray:print(name,np.percentile(value,[0,.01,1,25,50,75,99,99.99,100]))
    for val in (np.abs(m),fm,np.abs(o/v-m),np.abs(v-1)):
        print(np.array([np.mean(W*(val>z))/1.29 for z in (.15,.2,.25,.30,.35,.40,.45,.5,.55,.60)]))
if __name__=="__main__":stats(setup(1<<16))
