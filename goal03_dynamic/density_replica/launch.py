"""Supply the missing pathlib name in the frozen launcher without changing it."""
import sys
from pathlib import Path
import loss
loss.Path=Path
if __name__=='__main__':
    assert __debug__
    loss.main(sys.argv[1:])
