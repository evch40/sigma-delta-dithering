"""Uniform alignment. Scaled penalty for nominal rather than actual subtraction."""
from experiment import kernel
import numpy as np, csv
import matplotlib.pyplot as plt
from block import sweep
L=256
w=1/8
g=kernel(np.arange(-12*L,12*L+1)/L)
# Reconstruct over indices l+1..u with endpoint corrections only on the state part.
# Use filter weights g[l+1:u+1] in the direct mismatch term.
g=g[1:]
ac=np.fft.irfft(abs(np.fft.rfft(g,2*len(g)))**2,2*len(g))[:len(g)]
ac[1:]*=2
bs=2**np.arange(9)
fig,axes=plt.subplots(1,2,figsize=(7.06,2.61),layout='constrained')
plt.rcParams.update({'font.size':8,'pdf.fonttype':42})
with open('gain.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['gain_error','block','peak_input','scaled_matched','penalty','scaled_total','harmonic_tail'])
 for eps,co,sym in zip([0,.01,.05,.10],['#273348','#076c9f','#b64a12','#157255'],['o-','s--','^-.','D:']):
    v=[]
    for b in bs:
        # common admissible range for all positive gain errors up to 10%
        x,y,line=sweep(L,w*(1+eps),b)
        i=np.argmax(y*((x>=.07)&(x<=.93)))
        cost=(eps*w)**2/3*np.dot(ac[:b],1-np.arange(b)/b)
        wr.writerow([eps,b,x[i],y[i],cost,y[i]+cost,line[-1]])
        v.append(y[i]+cost)
    axes[0].plot(bs,v,sym,color=co,ms=3.4,lw=1.2,label=f'{eps:.0%}')
a=axes[0];a.set(xscale='log',yscale='log',xlabel='Samples per draw',ylabel='Peak scaled MSE on grid',title='(a)  Dither gain error, dc sweep')
a.set_xticks(bs,labels=bs);a.legend(ncol=2,frameon=False,fontsize=7,loc='upper left',title='Gain error',title_fontsize=7)
d=np.loadtxt('stress.csv',delimiter=',',skiprows=1).reshape(2,12,5,-1)
a=axes[1]
for i,(name,col) in enumerate(zip(['Independent','Four samples','Held','Two levels'],['#273348','#076c9f','#b64a12','#157255'])):
 r=d[0,[0,4,7,10],i+1]
 a.errorbar(np.arange(4)+(i-1.5)*.12,r[:,3],yerr=2*r[:,4],capsize=2,fmt='os^D'[i],color=col,label=name,ms=4)
a.set(ylabel='Scaled MSE',title='(b)  Bit simulation, near half scale',ylim=(0,.148))
a.set_xticks(range(4),labels=['Ideal','Gain','Noise','Combined'])
a.legend(frameon=False,ncol=2,fontsize=7,loc='upper left')
for a in axes:
 a.minorticks_off();a.tick_params(labelsize=7)
 a.title.set_fontsize(9);a.xaxis.label.set_fontsize(8);a.yaxis.label.set_fontsize(8)
 a.grid(alpha=.2);a.spines[['top','right']].set_visible(False)
fig.savefig('robust.pdf',metadata={'CreationDate':None})
