"""Float proposal in the enlarged space. No upstream file is changed."""
from setup_cols import *
import fit
assert Path(fit.__file__).resolve().parent==here
if __name__=='__main__':
    fit.load_control=expanded_space
    print(json.dumps(fit.propose(),indent=1))
