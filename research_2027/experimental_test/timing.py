"""Post-freeze sensitivity to exogenous jitter at the original family size."""
from pathlib import Path
import json,math,sys
import frozen as f

def cost(n,k,g,eps,c):
    if g and k==1:return math.inf
    a=eps*k/(k-1-eps) if g else eps
    return (n-k)/(k+g)*math.log1p(c*(-math.log1p(-a))/math.e)

def run(out):
    rows={g:json.loads((out/(g+'_grid.json')).read_text()) for g in f.GROUPS}
    motor=json.loads((out/'nord.json').read_text())
    result=[]
    for eps in (.0001,.001,.002,.005,.01):
        s={'eps':eps}
        for g,a in rows.items():
            hits=[]
            for j,r in enumerate(a,1):
                def safe(z):
                    return max(min(z['logs'][i][u]-cost(r['frames'],z['k'],i,eps,4.)
                              for i in (0,1)) for u in range(3))
                if any(z['passed'] and safe(z)>=f.CUT for z in r['grid']):
                    hits.append(j)
            s[g]=hits
        m=s['motor']=[]
        for n,t,k,l in motor['records'][0]['hits']:
            safe=l-max(cost(n,k,g,eps,4.92) for g in (0,1))
            m.append([t/10000,k,safe,bool(safe>=motor['cut'])])
        print(eps,len(s['live']),len(s['de']),sum(z[-1] for z in m),round(m[-1][-2],3))
        result.append(s)
    f.save(result,out/'timing.json')

if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'out'))
