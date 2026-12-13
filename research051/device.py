import os,sys
from pathlib import Path
p=Path(os.environ['TEMP'])/'tirg_static_cuda'
sys.path.insert(0,str(p))
dirs=list((p/'nvidia').glob('*/bin'))
handles=[os.add_dll_directory(str(d)) for d in dirs]
os.environ['PATH']=os.pathsep.join(map(str,dirs))+os.pathsep+os.environ['PATH']
os.environ['CUDA_PATH']=str(p/'nvidia/cuda_runtime')
import cupy as cp
if __name__=='__main__':
 print(cp.cuda.runtime.getDeviceCount())
 print(cp.fft.rfftn(cp.arange(8,dtype='float64')))
