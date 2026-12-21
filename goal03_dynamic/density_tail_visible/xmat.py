from moments_ou import *
sys.path.insert(0,str(here.parent/'density_hodge_product'))
import contract as ct
def xs():
    data=load('density_hodge_product/bins')
    N={tuple(p):n for b in data['bins']for row in b for p,m,n in row}
    B=[[{tuple(p):F(m,n*comb(d,j)*data['scale']**2)for p,m,n in row}for j,row in enumerate(b)]
       for d,b in enumerate(data['bins'])]
    return B,N
