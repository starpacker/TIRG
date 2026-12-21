"""Re-evaluate D_i=B_i+q_iX_i. Only its quadratic coefficient differs from R_i."""
import os
os.environ['OMP_NUM_THREADS']='1'
os.environ['OPENBLAS_NUM_THREADS']='1'
from check_dir import *
import check as tensors
old=tensors.b2
def forward(i,j,k,kind):
    if kind=='D':return -F('.412')+F(i+j-k,100)
    return old(i,j,k,kind)
assert tensors.bins is bins
tensors.b2=forward
def eval_all():
    stationary=min(F(read('six_static2/checked.json')['abs_upper']),F(contrast['static']['upper']))
    original=read('mark_drift/checked.json')
    output={}
    for slot,k in enumerate(K):
        a=one(slot,'D')
        alt=F(original[str(k)]['R']['absolute'])+2*F(original[str(k)]['U']['absolute'])
        T=2*(k+mass)*stationary
        a['D_from_R_U']=out(alt)
        a['stationary']=out(stationary)
        a['reverse_lower']='-'+out(T+F(a['upper']))
        a['reverse_upper']=out(T-F(a['lower']))
        a['reverse_absolute']=out(T+min(alt,F(a['absolute'])))
        output[k]=a
    return output
if __name__=='__main__':
    if len(sys.argv)>1:
        print(json.dumps({k:{'D':run(s,'D')} for s,k in enumerate(K)},indent=2))
    else:print(json.dumps(eval_all(),indent=2))
