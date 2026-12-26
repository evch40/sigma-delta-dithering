"""DC losses via stationary block covariance, with explicit harmonic tail control."""
import numpy as np, csv
from experiment import kernel
import matplotlib.pyplot as plt
def cov(b,w,M,N):
    # P[d] = E exp(2 pi i m sum of d increments), uniform block alignment
    m=np.arange(1,M+1)[:,None]
    h=np.arange(b+1)
    s=np.sinc(w*m*h)
    u=s[:,:b].copy();u[:,0]=0
    conv=np.fft.irfft(np.fft.rfft(u,2*b)**2,2*b)
    # first residual length 1..b, last length 0..b-1
    conv[:,:b]+=u
    conv[:,b:]+=s[:,b:]*s[:,:b]
    conv[:,:b]+=s[:,:b]*(b-h[:b])
    # d=k*b+r. For k>=1 residual length b counted in convolution.
    out=np.empty((M,N))
    out[:,:b]=conv[:,:b]/b
    # for d<b use length>d; for k>=1 neither the no-crossing term nor length 0 applies
    base=(conv[:,:b]-s[:,:b]*(b-h[:b]))*s[:,b:]+conv[:,b:]
    out[:,b:2*b]=base/b
    for j in range(2*b,N,b): out[:,j:j+b]=out[:,j-b:j]*s[:,b:]
    return out
def sweep(L,w,b,M=128,G=65536):
    c=-2*np.diff(kernel(np.arange(-12*L,12*L+1)/L))
    N=len(c)
    ac=np.fft.irfft(abs(np.fft.rfft(c,2*N))**2,2*N)[:N]
    ac[1:]*=2
    P=cov(b,w,M,N)
    y=np.zeros(G)
    for m,row in enumerate(P,1):
        y+=np.fft.fft(ac*row,G).real[(np.arange(G)*m)%G]/(2*np.pi**2*m*m)
    # bound neglected positive quadratic forms via row norm
    a=1/(np.pi*(M+1)*w)
    tail=ac[0]*(1+2*a*b/(1-a))/(2*np.pi**2*M)
    x=np.arange(G)/G
    use=(x>=w/2)&(x<=1-w/2)
    i=np.argmax(y*use)
    return x,y,[L,w,b,M,x[i],y[i],tail]
if __name__=='__main__':
    plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False})
    fig,(ax,ay)=plt.subplots(1,2,figsize=(7.1,2.65),layout='constrained')
    with open('blocks.csv','w') as f:
        wr=csv.writer(f); wr.writerow(['density','swing','block','harmonics','argmax','scaled_max','tail_bound'])
        for w,col,ma in zip([1/32,1/16,1/8],['#983b15','#006493','#00735c'],['o','s','^']):
            z=[]
            for b in 2**np.arange(8):
                x,y,line=sweep(256,w,b);wr.writerow(line);z.append(line[-2])
                if w==1/16 and b in [1,4,16]:
                    i=[1,4,16].index(b);keep=(x>=.44)&(x<=.56)
                    ax.plot(x[keep],y[keep],['-','--','-.'][i],lw=1.35,color=['#983b15','#006493','#00735c'][i],label=f'b = {b}')
            ay.plot(2**np.arange(8),z,marker=ma,color=col,lw=1.3,ms=4,label=f'w = 1/{int(1/w)}')
    ax.set(xlabel='Normalized dc input',ylabel='Scaled MSE',title='(a)  Local response, w = 1/16',yscale='log')
    ay.set(xlabel='Samples per draw, b',ylabel='Largest scaled MSE on grid',title='(b)  Sweep over admissible dc inputs',yscale='log',xscale='log')
    ay.set_xticks(2**np.arange(8),labels=2**np.arange(8))
    for a in (ax,ay):a.grid(alpha=.2);a.legend(fontsize=7,frameon=False);a.minorticks_off()
    fig.savefig('blocks.pdf',metadata={'CreationDate':None})
