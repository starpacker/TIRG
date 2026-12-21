from remerge import *
import numpy as np
def run():
    C,S,data=build()
    z=9.2925
    f={a:float(b)for a,b in t.g.ph.force().items()}
    tot,by=Counter(),Counter()
    for (i,rem,j),rows in data.items():
        A,E,grp=view(i,rem)
        # Bernstein degree 20 enclosures from the signed entries
        B=[]
        for n,row in rows.items():
            a,e=k.powers(row)
            assert e<F('1e-18')
            B.append(np.array([sum(x*y for x,y in zip(a,c0))/(k.S*k.M)for c0 in k.C]))
        B=np.array(B,dtype=float)
        G=gram(A,grp)
        Gn={d:np.array(g,dtype=float).reshape((4,4))for d,g in G.items()}
        fg=f[k.rates[i]]*z**.375*np.exp(2*40.497*.375*float(h)*(j+1))
        opts=[]
        for r in range(10,81,2):
            w=3/8-(3-len(A))/r
            p=1/w
            g0=sum((p-1)**d*g for d,g in Gn.items())
            x=np.sqrt(((g0@B)*B).sum(axis=0)).mean()
            y=fg*prod(fac(nt*r//2)**(1/r)/(c.q[a]/500)**(nt/2) for word in E for a,nt in Counter(word).items())*x
            opts.append((y,r))
        y,r=min(opts)
        base=np.sqrt(((sum(Gn.values())@B)*B).sum(axis=0)).mean()*np.prod([(c.q[a]/500)**-.5 for w in E for a in w])
        by[i,len(A)]+=y*1e6
        tot[len(A)]+=y*1e6
        tot['base']+=base*1e6
        print('%d %2d %d %.5g %.5g %.5g'%(i,r,len(A),y*1e6,base*1e6,fg),rem,j)
    print(by,tot)
if __name__=='__main__':run()
