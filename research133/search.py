from sdp import *
if __name__=='__main__':
 X,var=solve(1,.75,16,.44,180)
 jump,off=layout()
 full=build(1,.75)[0]
 skew=np.concatenate([(X[i:j].reshape(M.shape)*np.sqrt(np.outer((32*(a+1)-256)*b,(32*(a+1)-256)*b))-M).ravel() for (M,R,a,b),i,j in zip(full,off,off[1:])])
 print('variance',var,'err',abs(skew+skew[jump]).max())
 Z=np.rint(skew*4096).astype('int64')
 print(abs(Z+Z[jump]).max())
 np.savez_compressed(Path(__file__).with_name('skew.npz'),Z=Z)
