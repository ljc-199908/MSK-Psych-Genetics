"""Use stock project LDSC with full-precision numerical log formatting."""
import runpy
import sys
from pathlib import Path
import numpy as np
path = Path(sys.argv.pop(1))
sys.path.insert(0,str(path.parent))
np.set_printoptions(precision=16)
runpy.run_path(str(path),run_name='__main__')
