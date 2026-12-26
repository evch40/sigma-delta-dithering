"""Independent numerical checks of finite identities, using small problems where direct sums suffice."""
from itertools import product
from fractions import Fraction
import numpy as np
from experiment import kernel
from block import cov
from math import gcd
rng=np.random.default_rng(48412)
# Integer floor controller, Fourier coefficients, and grid translation at ties
for q in (8,9,17,19,26,35,43,61):
 p=next(k for k in range(q//8,0,-1) if gcd(k,q)==1)
 for offset in (-q-1,0,1,q//2,q+1):
  for K in (-53,0,39):
   j=np.arange(q)
   B=((offset+j+p*K)%q)/q-.5
   a=np.fft.fft(B)/q
   assert abs(a[0]+.5/q)<1e-13
   assert np.max(abs(abs(a[1:])-1/(2*q*np.sin(np.pi*j[1:]/q))))<1e-13
   assert np.max(abs(a-np.fft.fft((offset+j)%q/q-.5)/q*np.exp(2j*np.pi*j*p*K/q)))<2e-12
for Q in (8,9,16,32,63,128):
 a,b,c,d=0,1,1,Q
 for i in range(10):
  a,b,c,d=c,d,c+a,d+b
  m=np.arange(1,d)
  dist=np.minimum(m*c%d,d-m*c%d)/d
  assert np.min(dist*m)>=1/(Q+2)
  assert np.sum(1/(m*m*dist))<3*Q
print('reset DFT, continued fraction separation and small divisors: pass')
# Explicit block intersections, against accelerated covariance
for b in (1,2,3,4,8,16,31,64,128,256):
 for w in (1/32,.101,1/8):
  P=cov(b,w,9,b*5)
  for d in {0,b-1,b+1,2*b,3*b+1,5*b-1}:
   terms=[]
   for alignment in range(b):
    lens=np.bincount((np.arange(d)+alignment)//b)
    terms.append(np.prod(np.sinc(np.arange(1,10)[:,None]*w*lens),axis=1))
   assert np.max(abs(P[:,d]-np.mean(terms,axis=0)))<1e-12
print('random-alignment covariances by segment enumeration: pass')
# No Fourier expansion: conditional reset integral split exactly at saw jumps
for b in (1,2,4,8):
 n=8
 w=1/8
 h=rng.normal(size=n);h/=sum(h)
 x=rng.uniform(.25,.75,n)
 for gamma in (-.20,.01,.1):
  vals=[]
  for v in product([-.5*w,.5*w],repeat=n//b):
   D=np.repeat(v,b)
   S=np.r_[0,np.cumsum(x+(1+gamma)*D)]
   pts=np.unique(np.r_[0.,(-S)%1,1.])
   z=(pts[1:]+pts[:-1])/2
   states=(z[:,None]+S)%1
   bits=np.diff(np.floor(z[:,None]+S),axis=1)
   assert np.isin(bits,[0,1]).all()
   F=2*np.diff(states,axis=1)@h
   E=2*(x+D-bits)@h
   assert np.max(abs(F-E-2*gamma*(D@h)))<1e-12
   vals.append(np.diff(pts)@(E**2-F**2))
  assert abs(np.mean(vals)-(gamma*w)**2*np.sum(h.reshape(-1,b).sum(axis=1)**2))<1e-12
print('nominal subtraction identity by integrating over all reset intervals: pass')
# Finite stencil convergence and normalized energy
for L in (16,32,128,256,512):
 t=np.arange(-12*L,12*L+1)/L
 g=kernel(t)
 idx=np.linspace(0,len(t)-1,137,dtype=int)
 f=(np.arange(8192)+.5)/8192
 z=np.maximum(2*f-1,1e-12)
 G=1/(1+np.exp(np.clip(1/(1-z)-1/z,-700,700)))
 gs=2*np.cos(2*np.pi*t[idx,None]*f)@G/len(f)
 assert max(abs(g[idx]-gs))<1e-12
 assert abs(g[1:].sum()/L-1)<1e-4
 assert abs((g[1:]@g[1:])/L-2*G@G/len(f))<1e-5
print('quadrature refinement, record mass and energy: pass')
# Check reported grid choices, allowing the harmonic error for all choices
data=np.loadtxt('blocks.csv',skiprows=1,delimiter=',')
for rows in data.reshape(3,8,-1):
 k=np.argmin(rows[:,5])
 assert rows[k,1]*rows[k,2]==.5
 assert rows[k,5]+rows[k,6]<np.delete(rows[:,5],k).min()
print('grid minimizers including harmonic residual bounds: pass')
# Evaluate triangular gain penalty by direct alignment summation
g=kernel(np.arange(-3071,3073)/256)
for eps,b,x,matched,cost,total,tail in np.loadtxt('gain.csv',skiprows=1,delimiter=','):
 b=int(b)
 S=np.mean([sum(np.bincount((np.arange(len(g))+j)//b,weights=g)**2) for j in range(b)])
 assert abs(cost-(eps/8)**2*S/3)<1e-11
 assert abs(total-matched-cost)<1e-12
print('gain sweep using explicit block weights: pass')
