"""Finite-grid switched design and independent block dither on varying inputs."""
import numpy as np, csv
from experiment import kernel
rng=np.random.default_rng(401)
L=256
H=16384
n=np.arange(-12*L,12*L)
c=-2*np.diff(kernel(np.arange(-12*L,12*L+1)/L))
N=8192
with open('tones.csv','w') as f:
    wr=csv.writer(f);wr.writerow(['amplitude','policy','mean','standard_error'])
    for amp in [0,.05,.25]:
        out=[[] for _ in range(5)]
        for t in range(N//128):
            phase=rng.random((128,1))
            X=.5+5/(32*L)+amp*np.cos(2*np.pi*(n/(4*L)+phase))
            S=np.cumsum(X,axis=1);S-=S[:,[12*L]]
            for i,name in enumerate(['None','iid','Block 4','Held','Switched']):
                z=rng.random((128,1))
                if i==0:a=0
                if i==1:a=np.cumsum((rng.random(S.shape)-.5)/8,axis=1)
                if i==2:
                    d=np.repeat((rng.random((128,len(n)//4))-.5)/8,4,axis=1)
                    a=np.cumsum(d,axis=1)
                if i==3:a=(rng.random((128,1))-.5)*n/8
                if i==4:
                    U,A=rng.integers(H,size=(2,128,1))
                    a=((U+n*A)//H-n/2)/9
                    z=rng.integers(9,size=(128,1))/9
                out[i].extend((((S+a+z)%1-.5)@c)**2)
        for name,v in zip(['None','iid','Block 4','Held','Switched'],out):
            wr.writerow([amp,name,np.mean(v),np.std(v,ddof=1)/np.sqrt(N)])
