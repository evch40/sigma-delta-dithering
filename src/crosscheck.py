"""Independent Monte Carlo check of the block harmonic sum."""
from experiment import kernel
import numpy as np,csv
L=256
n=np.arange(-12*L,12*L)
c=-2*np.diff(kernel(np.arange(-12*L,12*L+1)/L))
rng=np.random.default_rng(9401)
with open('validation.csv','w') as f:
    wr=csv.writer(f);wr.writerow(['w','b','x','harmonic_sum','MC','SE','z'])
    for row in list(csv.reader(open('blocks.csv')))[1:]:
        _,w,b,_,x,y,t=map(float,row)
        b=int(b)
        if w!=1/16 or b not in [1,8,128]:continue
        v=[]
        for i in range(128):
            # uniform phase of boundaries, new independent voltage for each block
            r=rng.integers(b,size=(256,1))
            D=rng.uniform(-w/2,w/2,(256,len(n)//b+1))
            S=np.cumsum(x+D[np.arange(256)[:,None],(n-n[0]+r)//b],axis=1)
            v.extend((((S+rng.random((256,1)))%1-.5)@c)**2)
        se=np.std(v,ddof=1)/np.sqrt(len(v))
        z=(np.mean(v)-y)/se
        wr.writerow([w,b,x,y,np.mean(v),se,z])
        assert abs(z)<5+t/se
