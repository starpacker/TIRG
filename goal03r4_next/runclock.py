"""Windows run chronometer. No OS plan, display, file association or registry changes."""
import ctypes as C
from ctypes import wintypes as W
from datetime import datetime
import time,sys,tempfile
from pathlib import Path
kernel=C.windll.kernel32
def stamp():
    t=C.c_uint64()
    assert kernel.QueryUnbiasedInterruptTime(C.byref(t))
    return round(t.value/1e7,3)
def power():
    status=(C.c_ubyte*12)()
    if not kernel.GetSystemPowerStatus(C.byref(status)):return -1
    return status[0]
def record():
    return (datetime.now().astimezone().isoformat(timespec='seconds'),round(time.time(),3),stamp(),power())
def run(prefix,seconds):
    start=stamp()
    stop=Path(tempfile.gettempdir())/(prefix+'.stop')
    try:
        while stamp()-start<seconds and not stop.exists():
            flags=0x80000000
            if power()==1:flags |= 1  # active compute on AC only
            ok=kernel.SetThreadExecutionState(W.DWORD(flags))
            print(*record(),int(bool(ok)),flush=True)
            time.sleep(30)
    finally:
        kernel.SetThreadExecutionState(W.DWORD(0x80000000))
        print(*record(),'end',flush=True)
if __name__=='__main__':
    if len(sys.argv)==3:run(sys.argv[1],int(sys.argv[2]))
    else:print(*record())
