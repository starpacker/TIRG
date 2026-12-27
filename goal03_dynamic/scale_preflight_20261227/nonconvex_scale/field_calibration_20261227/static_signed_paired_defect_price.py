"""Signed paired time defect, reuses frozen aggregate moment receipts only."""
from static_reverse_negative_price import *
def compute(C,E,Z,rates,mat,Jup,points,t=.004):
    n=C.shape[-1]//2;q,w=leggauss(28);s=t*(q+1)/2;w=w*t/2;out=[]
    for cam in range(2):
        D0=mat[cam,0];M=np.array([C[cam,i,i]for i in range(4)])
        sup=sup_grad(list(CAM)[cam],rates[cam]);Hup=np.sqrt(Z[cam,:,:,0])+Jup*sup;Ew=Z[cam,:,:,1];cross=Z[cam,:,:,2:]
        def timed(nodes,lam):
            v=np.array([[expm(z*m)[:,0]for m in D0]for z in nodes]);vd=np.einsum('fij,tfj->tfi',D0,v)
            R=np.concatenate([vd,-v],axis=2);L=np.concatenate([np.zeros_like(v),v],axis=2)
            r=np.maximum(0,np.einsum('tfi,fij,tfj->tf',R,M,R))
            l=np.maximum(0,np.einsum('tfi,fij,tfj->tf',L,M,L));en=np.maximum(0,np.einsum('tfi,fij,tfj->tf',v,E[cam],v))
            z0=vd-lam*v
            num=np.maximum(0,abs(np.einsum('tfi,fgi->tfg',z0,cross))-np.sqrt(r[:,:,None])*Hup[None,:,:])
            neg=(num*num/(lam*Ew[None,:,:]+Hup[None,:,:]**2))/lam
            A=np.maximum(0,l/lam+en-neg.max(2))
            return np.sqrt(r),A
        allcand=[[]for _ in range(3)]
        for m in (.25,.5,1.,2.,4.):
            lam=m/t;rb,_=timed(s,lam);quad=np.zeros(3);current=np.zeros(3)
            for b,wb,r0 in zip(s,w,rb):
                u=t-b;ua=u*(q+1)/2;wa=ww0=w/t*u
                ra,aaq=timed(ua,lam)
                # h=t-a-b. Actual contraction and weighted adjoint energy
                for i in range(3):
                    j=3
                    quad[i]+=2*wb*np.dot(wa,ra[:,i])*r0[j]
                    af=np.sqrt(np.dot(wa*np.exp(2*lam*(u-ua)),aaq[:,i]));ag=np.sqrt(np.dot(wa*np.exp(2*lam*(u-ua)),aaq[:,j]))
                    current[i]+=np.sqrt(2)*wb*(af*r0[j]+ag*r0[i])
            for i in range(3):allcand[i].append([m,float(quad[i]),float(current[i]),float(quad[i]+current[i])])
        aout=[]
        for i in range(3):
            v=min(allcand[i],key=lambda x:x[3]);aout.append(dict(point=float(points[cam,i]),error=v[3],quadratic=v[1],current=v[2],nominal_separate=bool(abs(points[cam,i])>v[3]),candidates=allcand[i]))
        out.append(aout)
    return out
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;rates=[tuple(float(M.K[M.idx[p]]+M.m[0])for p in ps)for ps in CAM.values()]
    Mo=np.load(HERE/f'R{R}_static_finite_gap_shell_moments.npz');C,E=Mo['C'],Mo['E']
    Z=json.loads((HERE/f'R{R}_static_reverse_negative_price.json').read_text())['roots'];bil=json.loads((HERE/f'R{R}_static_finite_gap_bilinear_control.json').read_text())['roots'];out=[]
    for held in range(2):
        mat=fit(C[1-held,1].mean(0),E[1-held,1].mean(0),rates);lev=[]
        for l in (0,1):
            v=Z[held][l];point=np.array(bil[held]['coarse_fine'][l]['mean'])[...,2]
            lev.append(compute(C[held,l].mean(0),E[held,l].mean(0),np.array(v['w_moments']),rates,mat,np.sqrt(v['current_sq_nominal']),point))
        out.append(lev);print(R,held,'B signed paired error/point',[(q['error'],q['point'],q['quadratic'])for q in lev[1][1]],flush=True)
    (HERE/f'R{R}_static_signed_paired_defect_price.json').write_text(json.dumps(dict(R=R,scope='fixed gap paired residual direction identity; aggregate old unordered static moments; nominal only',roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)
