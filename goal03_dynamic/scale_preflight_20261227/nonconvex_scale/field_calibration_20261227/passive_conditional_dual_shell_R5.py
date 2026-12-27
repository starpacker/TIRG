"""Focused R5 old-rule mathematical high-only dual residual improvement."""
from passive_conditional_high_dual_qmc import *
def expanded(M,pre):
    p,q,l=pre[:3];K=np.maximum.reduce([M.K[p],M.K[q],M.K[l]]);C=pre[3]
    cuts=[45,90,int(M.K.max())];out=[];last=0
    for cut in cuts:
        out.append(C*((K>last)&(K<=cut))[None,:]);last=cut
    return tuple(list(pre[:3])+[np.concatenate(out,axis=0),pre[4],pre[5]])
def main():
 R=5;M=FieldStrang(R,PARAM[R][0],0,H).model;pre=list(setup(M));ip,iq,il=pre[:3];pre[3]=pre[3]*((ip!=M.i0)&(iq!=M.i0)&(il!=M.i0))[None,:]
 ex=expanded(M,pre);roots=[];splines=[]
 for seed in ROOTS:
    X,lw,m=proposal(M,9,seed);w=np.exp(lw-logsumexp(lw));spline,rec=conditional(M,seed);splines.append(spline)
    prim,dual,raw=gather_high(M,X,pre)
    rows=[]
    for j in range(0,len(X),4):
        Y=X[j:j+4];B=drift(M,Y);P,A=decompose(M,Y,B);a,G=get(M,Y,ex)
        G=G[:,:len(ex[3]),:];G[:,:,M.i0]=0
        phi=np.einsum('nki,ni->nk',G,Y.conj()).real/3;Lp=np.einsum('nki,ni->nk',G,P.conj()).real
        rows.append([phi,Lp])
    roots.append((prim,raw,w,np.concatenate([q[0]for q in rows]),np.concatenate([q[1]for q in rows])))
 old=json.loads((HERE/'R5_passive_conditional_high_dual_qmc.json').read_text())['roots'];split=json.loads((HERE/'R5_passive_split_poisson_qmc.json').read_text())['roots'];out=[]
 for held in range(2):
    tr=1-held;d,z,w,phi,Lp=roots[tr];dh,zh,wh,phih,Lph=roots[held];spline=splines[tr]
    y=z[:,1]+spline(z[:,0],1)-spline(z[:,0])*z[:,2]
    beta=ls(Lp,y,w)
    p,aa,L0,Lt=d;co=np.empty((2,len(PAIRS),L0.shape[-1]))
    for cam in range(2):
        for k in range(len(PAIRS)):co[cam,k]=ls(L0[cam,:,k],p[cam,:,k],w)
    p,aa,L0,Lt=dh;R0=p-np.einsum('cnki,cki->cnk',L0,co);rg=aa-np.einsum('cnki,cki->cnk',Lt-L0,co)
    Rchi=zh[:,1]+spline(zh[:,0],1)-spline(zh[:,0])*zh[:,2]-Lph@beta
    K=rg-(phih@beta)[None,:,None]*R0
    mean=np.einsum('n,cnk->ck',wh,K);m=np.array(split[held]['passive_held']['mean']);ctrl=mean-(m[...,2]-m[...,4]);e1=float(np.sqrt(wh@(Rchi*Rchi)));e0=np.sqrt(np.einsum('n,cnk->ck',wh,R0*R0));err=e0*e1/(9+PARAM[R][0])
    print('held',held,'dual RMS old/new',old[held]['conditional_dual_RMS'],e1,'B controlled',ctrl[1,[2,4,5]].tolist(),'error',err[1,[2,4,5]].tolist(),flush=True)
    out.append(dict(held=held,old=old[held]['conditional_dual_RMS'],new=e1,controlled=ctrl.tolist(),nominal_error=err.tolist(),beta=beta.tolist()))
 (HERE/'R5_PASSIVE_CONDITIONAL_DUAL_SHELL.json').write_text(json.dumps(dict(scope='same known passive Gibbs quadrature nodes; high-only symmetric triad shell dual trial; nominal only, no acquisition',roots=out),indent=2)+'\n')
if __name__=='__main__':main()
