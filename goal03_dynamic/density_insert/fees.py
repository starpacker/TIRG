"""Assess the all-degree OU mark against the mixed stationary estimate, never against KL."""
import sys,json
from pathlib import Path
desk=Path(__file__).resolve().parent
sys.path.insert(0,str(desk.parent/'density_lag_four'))
from tighter import circular,f,fees,np
def load0(name):return json.loads((desk/(name+'.json')).read_bytes())
def project(i,amplitude):
    # OU marks are already collapsed, so apply no additional real semigroup.
    field=f.read('density_multiplier_t/inputs.json')['moments'][str(tuple(sorted(map(abs,i))))]
    E=(amplitude**2)[:,None]
    pnorm=lambda p:float(circular(E,p)[0])
    return [pnorm(2),pnorm(4),min(pnorm(2*t/(t-2))*float(field[str(t)])for t in range(4,25,2)),float(field['2'])]
def run():
    A=load0('energy')
    L=load0('remainder')['fields']
    C=load0('../density_insert_contact/block')['summary']
    D=load0('../density_insert_contact/direct')
    val={}
    for s in 'acd':
        x=np.array(A[s])
        z=np.array(L[s]['orders'])
        v=np.array(C[s]['by_degree'])
        z[:len(v)]+=v[:,3]+v[:,6]
        x+=z
        x[0]=0
        for n in range(1,5):
            t=D[s][str(n)]['true_lambda']
            assert t<=x[n]
            x[n]=t
        val[s]=x
    ledger={}
    old=load0('../density_full_drift/enclosed')
    low=load0('../density_lag_four/price')['total']
    for d in [1,5,6,7]:
        W=[]
        for s,i in zip('acd',f.root):
            x=val[s].copy();x[:d]=0
            W.append(project(i,x))
        row=fees(W)
        row['mark_square']=row['fees'][0]**2/float(f.read('density_mark_center/camera_checked.json')['N_camera'])
        for i in range(3):W[i][:3]=np.array(W[i][:3])+np.array(low['matrix'][i][:3])
        mix=fees(np.array(W).tolist())
        row['with_partial_D4']=mix
        row['remaining_before_other_terms']=float(old['interval'][0])-mix['total']
        ledger[str(d)]=row
    return dict(scale='1e6 E O_sigma/h^2',pilot=True,orders={k:x.tolist()for k,x in val.items()},cuts=ledger,
        missing=['OU degrees below selected cutoff','real propagation from D4 input orders 5 to 9','certified time weights and arithmetic','preparation and step transfer'],gate_D=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
