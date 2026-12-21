"""Exact oriented dot checks, including zeros and repeated labels."""
from outer import *
from audit import mat,dot,transform_pair
from itertools import combinations_with_replacement
def plane(d):
    ids=[i for i,(a,b,c)in enumerate(M.K)if c==0 and
         (a*a+b*b<=1 or a==b and abs(a)==1)]
    words=[h for h in combinations_with_replacement(ids,d)if not any(map(sum,zip(*(M.K[i]for i in h))))]
    def value(h):return 2+sum((j+3)*i for j,i in enumerate(min(transform_pair(h,p)for p in range(4))))
    return np.array(words,np.uint8),np.array(list(map(value,words)),np.uint32)
def run():
    items={d:plane(d)for d in range(4,7)}
    with native4()as api:
        table=table4(api,items)
    count=0
    for r in range(4,7):
        gram={d:mat(d,r,items[d])for d in range(r,7)}
        for a,b in product(gram,repeat=2):
            for p in range(48):
                x=dot(gram[a],gram[b],p)
                assert x==table[p][r-4][a][b],(p,r,a,b,x,table[p][r-4][a][b])
                count+=1
    print('Direct ordered-row contractions, 4 through 6',count)
if __name__=='__main__':run()
