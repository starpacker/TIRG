"""Static development summaries only. No time stepping, trajectories, or confirmation reads."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

SOURCES = {
    4: ("TIRG_R4_zero_field_static_preflight_20261230.npz",
        "3aaf6afb005c9780f11f50a68085bfc924ceffc199af9e256aa05c275c8f4641"),
    5: ("TIRG_R5_zero_field_matched_20261230.npz",
        "a6c82184c0733c334f4ff448313ca2f6168a9c4cd7aa1bbea1d5ab8bcc3b424c"),
}
a = .18 * np.sqrt(3)


def predict(X, target):
    # First dimension is chain. Hold out a whole chain in each fold.
    pred = np.empty_like(target)
    for test in range(4):
        train = np.arange(4) != test
        design = X[train].reshape(-1, X.shape[-1])
        y = target[train].reshape(-1)
        if np.iscomplexobj(y):
            design = np.vstack((design.real, design.imag))
            y = np.r_[y.real, y.imag]
        coef, _, rank, _ = np.linalg.lstsq(design, y, rcond=None)
        assert rank == X.shape[-1]
        pred[test] = X[test] @ coef
    return pred


def statistics(x, y, V):
    # Coordinates represent real q, then one complex coordinate for each positive axis.
    weights = np.array([1]+[2]*(x.shape[-1]-1))
    dev = x-x.mean(axis=(0, 1), keepdims=True)
    spread = V * (np.abs(dev)**2 @ weights)
    loss = V * (np.abs(x-y)**2 @ weights)
    chi = spread.mean()
    return dict(chi=chi, risk=loss.mean(), explained=chi-loss.mean(),
                fraction=1-loss.mean()/chi,
                by_chain_explained=(spread-loss).mean(axis=1).tolist(),
                by_chain_risk=loss.mean(axis=1).tolist(),
                chi_per_real=(V*(np.abs(dev)**2).mean(axis=(0, 1))).tolist())


def zero(obs, R, beta):
    V = R**3
    q, A, G, C, D4, B, E5, R2, Z, b = obs[..., :10].transpose(2, 0, 1)
    assert np.allclose(Z, A+q*q, atol=1e-11, rtol=0)
    assert np.allclose(b, beta*q-q**3/18-q*A/6-C/18+a*G, atol=1e-11, rtol=0)
    design = np.stack((np.ones_like(A), A, G, C, D4, B, E5, R2), axis=-1)
    pred = predict(design, q)
    pred2 = predict(design, q*q)
    ans = statistics(q[..., None], pred[..., None], V)
    r = Z.mean()/6-beta
    proj = B+4*q*C+4*q*q*A
    assert np.min(B*A-C*C) >= -1e-10
    assert np.min(proj) >= -1e-10
    J = ((Z/6-beta)**2+proj/36).mean()
    thermal = 2/(r+np.sqrt(J))
    Hhat = ans["risk"]
    t = V*(b*b).mean()
    k = -V*((q-pred)*b).mean()
    score_floor = 1/Hhat+(r-k/Hhat)**2/(t-k*k/Hhat)
    error, error2 = q-pred, q*q-pred2
    drift = V*(B*error**2+2*C*error*error2+A*error2**2).mean()/36
    ans.update(H_floor=thermal, P_ceiling=ans["chi"]-thermal, drift_risk=drift,
               score_floor=score_floor, score_ceiling=1/thermal, curvature=r,
               Delta_ceiling=drift+2*r-2*score_floor,
               stationary_defect=1+V*((q-q.mean())*b).mean(), mean_b=b.mean(),
               drift2=t)
    full_Q = q**4+6*q*q*A+4*q*C+D4
    assert np.all(full_Q+1e-9 >= Z**2)
    r1 = r+9/R**2
    J1 = r1**2+(full_Q.mean()-Z.mean()**2)/36+4*a*a*G.mean()/(3*R**2)
    return ans, thermal+12/(r1+np.sqrt(J1))


def features(z, keys, R):
    # Compute ONLY the allowed Y polynomial contractions. No zero/first-shell inputs.
    k2 = (keys**2).sum(axis=1)
    z = z[..., k2 > 1]
    keys = keys[k2 > 1]
    keymap = {tuple(k): i for i, k in enumerate(keys)}
    out = []
    for target in np.vstack((np.zeros((1, 3), int), np.eye(3, dtype=int))):
        pairs = [(i, keymap[tuple(target-k)]) for i,k in enumerate(keys)
                 if tuple(target-k) in keymap]
        triples = [(i, j, keymap[tuple(target-k-h)]) for i,k in enumerate(keys)
                   for j,h in enumerate(keys) if tuple(target-k-h) in keymap]
        I, J = np.array(pairs).T
        pair = z[..., I]*z[..., J]
        grad = -(keys[I]*keys[J]).sum(axis=1)/(R*R)
        cube = np.zeros(z.shape[:-1], complex)
        for chunk in np.array_split(triples, max(1,len(triples)//96)):
            ii,jj,kk = chunk.T
            cube += (z[..., ii]*z[..., jj]*z[..., kk]).sum(axis=-1)
        out.append(np.stack((pair.sum(axis=-1), (pair*grad).sum(axis=-1), cube), axis=-1))
    return np.stack(out, axis=-2)


def seven(z, keys, R, q):
    keymap = {tuple(k): i for i,k in enumerate(keys)}
    target = [(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
    idx = [keymap[k] for k in target]
    x = z[...,idx]
    assert np.allclose(x[...,0],q,atol=1e-10,rtol=0)
    assert np.allclose(z[..., [keymap[tuple(-k)] for k in keys]],z.conj(),rtol=0,atol=1e-10)
    f = features(z,keys,R)
    assert np.abs(f[...,0,:].imag).max() < 1e-10
    d0 = np.concatenate((np.ones_like(q)[...,None],f[...,0,:].real),axis=-1)
    est = np.zeros_like(x)
    est[...,0] = predict(d0,x[...,0].real)
    est[...,1:] = predict(f[...,1:,:],x[...,1:])
    return statistics(x,est,R**3)

def run(folder):
    rows = []
    for R,(name,digest) in SOURCES.items():
        path = folder/name
        if not path.exists():
            path = folder/str(R)/"STATIC_DEVELOPMENT.npz"
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError(f"Wrong input for R={R}")
        with np.load(path,allow_pickle=False) as z:
            keys = z['keys'][z['low_indices']]
            assert np.max((keys**2).sum(axis=1))==9
            obs = z['physical_scalar']
            low = z['low_modes']
            for beta in (.15625, .234):
                j, = np.where(z['taus']==-beta)[0]
                for k,rate in enumerate(('coarse','fine')):
                    x = obs[:,k,j].transpose(1,0,2)
                    assert x.shape==(4,2667,12)
                    report, _ = zero(x,R,beta)
                    lowx = low[:,k,j].transpose(1,0,2)/np.sqrt(R)
                    grp = seven(lowx,keys,R,x[:,::4,0])
                    # Use moments at the same subsampled times for the block ceiling.
                    _, bound = zero(x[:,::4],R,beta)
                    grp.update(H_floor=bound,P_ceiling=grp['chi']-bound)
                    rows.append(dict(R=R,beta=beta,rate=rate,zero=report,seven=grp))
    return dict(scope="Zero-field retrospective development diagnostics. Not stationary bounds on the simulation.",
                sha256={str(R):v[1] for R,v in SOURCES.items()},rows=rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(json.dumps(run(args.folder),indent=2,allow_nan=False))
