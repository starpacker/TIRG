"""Exact rational bridge exposure leverage over all 2^16 MH flag schedules.
No trajectory acquisition. Physical nu pinned to binary float in anchor.npz.
"""
from fractions import Fraction as F
from itertools import product
from math import comb
import json
from pathlib import Path
from functools import lru_cache
a=F('.954');h=F('.001')
nu=F(8251551286086683,36893488147419103232)
def trans(A):return list(map(list,zip(*A)))
def mm(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)]for row in A]
def eye(n):return [[F(int(i==j))for j in range(n)]for i in range(n)]
def inverse(A):
    n=len(A);Z=[row[:] + E for row,E in zip(A,eye(n))]
    for j in range(n):
        piv=Z[j][j];assert piv>0
        Z[j]=[x/piv for x in Z[j]]
        for i in range(n):
            if i==j:continue
            d=Z[i][j]
            if d: Z[i]=[x-d*y for x,y in zip(Z[i],Z[j])]
    return [r[n:]for r in Z]
def times(s,A):return [[s*x for x in row]for row in A]
def add(A,B):return [[x+y for x,y in zip(a,b)]for a,b in zip(A,B)]
@lru_cache(None)
def cov(M,i,j):
    if min(i,j)==0 or max(i,j)==M:return F()
    if i>j:return cov(M,j,i)
    return 2*h/nu*a**(j-i)*(1-a**(2*i))*(1-a**(2*(M-j)))/((1-a*a)*(1-a**(2*M)))
def maxrow(A):return max(sum(abs(x)for x in row)for row in A)
def trace(A):return sum(A[i][i]for i in range(len(A)))
def upper(v):
 scale=10**10
 return float(F((v.numerator*scale+v.denominator-1)//v.denominator,scale))
def main():
 ss=list(map(F,['0','.05','.1','.25','.5','1']))
 results={s:[(F(0),None),(F(0),None)]for s in ss};intmax=(F(0),None);allaccept={};classes=0;count=0
 for counts in product(range(5),repeat=4):
    M=sum(counts);classes+=1;mult=comb(4,counts[0])*comb(4,counts[1])*comb(4,counts[2])*comb(4,counts[3]);count+=mult
    if M<=1:continue
    ids=[sum(counts[:i])for i in (1,2,3)]
    D=[[cov(M,i,j)for j in range(1,M)]for i in ids]
    C0=[[cov(M,i,j)for j in ids]for i in ids]
    Gram=mm(D,trans(D))
    T1=inverse(add(eye(3),C0))
    iw=trace(mm(T1,Gram))
    if iw>intmax[0]:intmax=(iw,counts)
    for s in ss:
        T=inverse(add(eye(3),times(s,C0)))
        Cs=mm(T,C0);Ds=mm(T,D)
        # PSD matrix spectral bounds via Gershgorin and Frobenius square.
        v=maxrow(Cs);f=sum(x*x for row in Ds for x in row)
        if v>results[s][0][0]:results[s][0]=(v,counts)
        if f>results[s][1][0]:results[s][1]=(f,counts)
        if counts==(4,4,4,4):allaccept[str(s)]={'obs_cov_row_upper':upper(v),'source_leverage_frob_sq':upper(f)}
 assert count==65536 and classes==625
 out={'scope':'all known flag schedules, fixed physical third endpoints and other fields, OU Gaussian reference only; actual MH score residual required','nu_exact':str(nu),'nu_anchor_blob':'6d6430c0107e87bd05c025bae4459ce19a748ded','patterns':count,'count_classes':classes,'precision_rows':[{'s':str(s),'obs_cov_operator_upper':upper(rs[0][0]),'obs_cov_worst_counts':rs[0][1],'source_leverage_frob_sq_upper':upper(rs[1][0]),'source_worst_counts':rs[1][1]}for s,rs in results.items()],'integrated_resolvent_trace_upper_white':upper(intmax[0]),'integrated_trace_worst_counts':intmax[1],'integrated_resolvent_trace_upper_physical':upper(nu*intmax[0]),'all_accepted':allaccept}
 print(json.dumps(out,indent=2));(Path(__file__).parent/'MH_BRIDGE_RESOLVENT_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
