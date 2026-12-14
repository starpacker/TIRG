from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research109/run.py').read_text().replace('exec(src)','pass'))
src=src.replace('L=M=H0=0','L=M=H0=0;asrc=[];anew=[]').replace('H0+=min','asrc.append(A[0]);H0+=min').replace('hsum+=np.minimum','anew.append(A);hsum+=np.minimum').replace('  out.append(np.stack',"""  np.savetxt(here/f'margin{group*4+i}_{k}.txt',np.column_stack([take,asrc,anew]))
  out.append(np.stack""")
exec(src)
