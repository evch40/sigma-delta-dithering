"""Run with Python 3, numpy and matplotlib. Outputs are deterministic."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import csv

rng=np.random.default_rng(431)
N=4096
def kernel(t):
    # inverse Fourier transform of smooth flat-top by midpoint rule
    f=(np.arange(2048)+.5)/2048
    u=np.maximum(2*f-1,1e-12)
    G=1/(1+np.exp(np.clip(1/(1-u)-1/u,-700,700)))
    return (np.cos(2*np.pi*t[:,None]*f)@G)/1024
def test(L):
    n=np.arange(-12*L,12*L+1)
    g=kernel(n/L)
    c=2*np.diff(-g)/L
    # n indexed from -12L to 12L-1. F is target minus reconstruction.
    x=.5+5/(32*L)
    means=[]
    for kind in range(4):
        values=[]
        for i in range(0,N,128):
            A,U,Z=rng.random((3,128,1))
            D=np.zeros((128,len(n)-1))
            if kind==1: D[:]=(A-.5)/8
            if kind==2: D=rng.uniform(-1/16,1/16,D.shape)
            if kind==3: D=(np.diff(np.floor(U+A*n),axis=1)-.5)/8
            v=np.column_stack([Z,Z+np.cumsum(x+D,axis=1)])%1
            err=(v[:,:-1]-.5)@c
            # independent sequential recursion and matched subtraction
            z=Z[:,0].copy(); direct=np.zeros(128)
            for j in range(D.shape[1]):
                z+=x+D[:,j]; q=np.floor(z); z-=q
                direct+=(x+D[:,j]-q)*g[j+1]
            direct=(2/L)*(direct+(Z[:,0]-.5)*g[0]-(z-.5)*g[-1])
            assert np.max(abs(direct-err))<1e-10
            values.extend((L*err)**2)
        means.append((np.mean(values),np.std(values,ddof=1)/np.sqrt(N)))
    return means
if __name__=="__main__":
    rates=2**np.arange(4,10)
    data=np.array([test(L) for L in rates])
    names=['No offset','Held','Independent','Switched']
    with open('results.csv','w') as f:
        w=csv.writer(f);w.writerow(['density','policy','scaled_mean','standard_error'])
        for l,row in zip(rates,data):
            for a,(b,c) in zip(names,row):w.writerow([l,a,b,c])
    plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False})
    fig,ax=plt.subplots(figsize=(3.48,2.45),layout='constrained')
    for (y,se),label,k,co in zip(data.transpose(1,2,0),names,['o-','s--','^-.','D:'],['#272d39','#076c9f','#b64a12','#157255']):
        ax.errorbar(rates,y,yerr=2*se,fmt=k,color=co,lw=1.25,ms=3,capsize=2,label=label)
    ax.set(xscale='log',yscale='log',xlabel=r'Sampling density $\lambda$',ylabel=r'$\lambda^2$ times mean squared error')
    ax.set_xticks(rates,labels=rates);ax.minorticks_off();ax.grid(alpha=.23);ax.legend(frameon=False,fontsize=7,ncol=2,loc="lower left");ax.set_ylim(bottom=0.0007);
    fig.savefig('performance.pdf',metadata={'CreationDate':None})
