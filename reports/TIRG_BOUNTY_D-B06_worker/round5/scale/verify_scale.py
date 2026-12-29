"""Read archived summaries only. No simulation, fitting, or external dependencies."""
from pathlib import Path
from hashlib import sha1
import json, math

base = Path(__file__).resolve().parent
def blob(name, expected):
    raw = (base/name).read_bytes()
    key = sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
    assert key == expected, name
    return raw.decode()

records = json.loads(blob("active_calibration.json","b887d8ebbc8ef1fa7a2686bc753b223d27bf0c03"))
code = blob("active_calibration.py.txt","6698df7feb91348a0c550ffc3343552f8d762286")
for item in ["stride=2","c*z[None]","X=Z[None]/","np.array_split(X[:,j],3)"]:
    assert item in code
assert [p["R"] for p in records] == [3,4]

def consistent(x,y):
    assert abs(x-y) <= 1e-13, (x,y)

def cross(corr,dt):
    threshold = math.exp(-1)
    j = next(i for i,x in enumerate(corr) if x<threshold)
    assert j>0
    return dt*(j-1+(corr[j-1]-threshold)/(corr[j-1]-corr[j]))

def static(row,leaveout=-1):
    parts = [(222+int(i%3==0),m,v,p) for i,(m,v,p) in enumerate(row["chain_segment_stats"]) if i//3!=leaveout]
    n = sum(t[0] for t in parts)
    assert n == 667*(4-(leaveout>=0))
    mu = sum(w*m for w,m,v,p in parts)/n
    s0 = sum(w*(v+(m-mu)**2) for w,m,v,p in parts)/n
    s1 = sum(w*p for w,m,v,p in parts)/n
    assert s0>s1>0
    b = math.sqrt(s0/s1-1)/math.tau
    if leaveout<0:
        for k,x in zip(["mean_zero","S0","S1","xi_over_L"],[mu,s0,s1,b]):
            consistent(row[k],x)
    return b

lengths,ratios,clock,loo = [],[],[],[]
print("R r_engineering r_bare xi/L xi_phys tau1_eng tau1_phys tau0_phys h/tau1 LOO_min LOO_max")
for p in records:
    R = p["R"]
    k = R/3
    assert (p["chains"],p["h"],p["burn"],p["sample"]) == (4,0.006,4.,8.)
    assert len(range(round(4/.006),round(12/.006),2)) == 667
    consistent(p["κ"],k)
    consistent(p["u_eff"],k)
    consistent(p["g_eff"],.02/math.sqrt(k))
    for row,r,m in zip(p["rows"],p["rs"],p["physical_r"],strict=True):
        consistent(m,r/k**2)
        b = static(row)
        x = b*math.tau*R/9
        a = cross(row["acf_first"],.012)
        z = cross(row["acf_zero"],.012)
        consistent(a,row["tau_first_shell"])
        consistent(z,row["tau_zero"])
        c = .004/a
        li = [static(row,i) for i in range(4)]
        lengths.append(x)
        ratios.append(b)
        clock.append(c)
        loo.append(li)
        print(R,r,*[f"{u:.7f}" for u in [m,b,x,a,a*k**2,z*k**2,c,min(li),max(li)]])
print("xi_max/xi_min",max(lengths)/min(lengths))
print("max_R4_beta/min_R3_beta",max(ratios[1:])/ratios[0])
print("max_R4_LOO/min_R3_LOO",max(map(max,loo[1:]))/min(loo[0]))
print("min_R4_h_tau/max_R3_h_tau",min(clock[1:])/clock[0])
print("max_h_tau/min_h_tau",max(clock)/min(clock))
print("min_common_rel_half_width",(max(clock)-min(clock))/(max(clock)+min(clock)))
print("z_exact_sensitivity",math.log(1.05/.95)/math.log(16))
for label,a,b in [("point",ratios[0],max(ratios[1:])),("LOO",min(loo[0]),max(map(max,loo[1:])))]:
    assert a>b
    print(label,"min_R3_R4_relative_half_width",(a-b)/(a+b))
