from nonconvex_coupling import *
rng=np.random.default_rng(202612270576);out=[]
for h in [.008,.004]:
 C=Chain(h=h);X=C.initial(rng,32)
 v=C.a*X+C.c*realnoise(rng,32,C.N);v[1]*=2
 batch=C.solve(v);single=np.concatenate([C.solve(v[i:i+1])for i in range(len(v))])
 perm=rng.permutation(len(v));again=C.solve(v[perm])[np.argsort(perm)]
 dup=C.solve(np.r_[v[:2],v[:2]])
 assert np.array_equal(batch,single) and np.array_equal(batch,again) and np.array_equal(dup[:2],dup[2:])
 out.append(dict(h=h,n=32,single_batch_equal=True,permutation_equal=True,duplication_equal=True,max_residual=C.maxres))
(here/'audit_row_local_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out))
