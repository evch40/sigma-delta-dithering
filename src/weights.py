import numpy as np
from experiment import kernel
np.savetxt('weights.txt',kernel(np.arange(-1535,1537)/128))
