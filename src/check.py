from block import cov,sweep
import numpy as np
for b in 2**np.arange(8):
    w=1/16
    P=cov(b,w,128,1024)
    for d in [0,1,b-1,b,b+1,2*b,3*b+3,1013]:
        m=np.arange(1,129)
        v=np.zeros(128)
        for r in range(1,b+1):
            k,u=divmod(max(d-r,0),b)
            v+=np.sinc(m*w*min(d,r))*np.sinc(m*w*b)**k*np.sinc(m*w*u)/b
        assert np.max(abs(v-P[:,d]))<1e-12
print('covariance verified')
