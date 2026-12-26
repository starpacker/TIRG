from continuous_cubic_projection import *
rng=np.random.default_rng(202612270519);dt=.004;n=4;A,Pc=camera_operator(dt)
x=realnoise(rng,1);z=np.array([realnoise(rng,1)for _ in range(n)]);eta=np.array([realnoise(rng,1)[:,obs]for _ in range(5)])
cam=(A@np.concatenate([x[None,:,obs],z[:,:,obs],eta],axis=0).transpose(2,0,1)).transpose(1,2,0)
start=time.time();a,b=cont_project(Cond(cam),24)
d={'seed':202612270519,'camera_max':float(np.max(abs(cam))),'J':24,'static_rank':a[0].tolist(),'dynamic_rank':b[0].tolist(),'elapsed':time.time()-start}
print(json.dumps(d),flush=True);(here/'high_quadrature.json').write_text(json.dumps(d,indent=2)+'\n')
