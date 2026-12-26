"""Finite checks of the short-lag argument and the gain-risk decomposition.
Run after gain.py. These checks do not certify the asymptotic constants.
"""
from fractions import Fraction as F
import csv
import numpy as np
from experiment import kernel
# Check the worst sum of squared block intersections, including negative starts.
count=0
for lam in (16,64,256,1024):
 for b in (1,2,5,16,31,64,257,1025):
  for d in (1,2,3,7,16,65,257):
   squares=[]
   for n in range(-b,0):
    first=min(d,b-n%b)
    k,r=divmod(d-first,b)
    squares.append(first*first+k*b*b+r*r)
   assert max(squares)<=min(d*d,b*d)
   for s in (F(0),F(1,128),F(1,32),F(1,16)):
    y=min(s,b*s*s)
    for var in (F(0),F(1,1024)):
     if d*(y+var+F(1,lam))<=1:
      assert s*s*max(squares)+d*var<=d*(y+var)
     if lam*y>1:
      assert s*s*min(F(b,lam),1)>=y/lam
     count+=1
print(count,'parameter combinations passed')
# Independently evaluate direct gain penalties as sums of squared block masses
# for every alignment. Use the bit window (left endpoint excluded).
lam=256
g=kernel(np.arange(-12*lam+1,12*lam+1)/lam)
mass={}
with open('gain.csv') as fp:
 rows=list(csv.DictReader(fp))
assert len(rows)==36
for row in rows:
 b=int(row['block'])
 if b not in mass:
  mass[b]=np.mean([np.sum(np.add.reduceat(g,np.r_[0,np.arange(r,len(g),b,dtype=int)])**2)
                   for r in range(1,b+1)])
 pred=4*float(row['gain_error'])**2*(1/8)**2/12*mass[b]
 assert abs(pred-float(row['penalty']))<1e-12
 assert abs(pred+float(row['scaled_matched'])-float(row['scaled_total']))<1e-12
print('36 gain decompositions passed')
# Check the finite Fourier translation identity used in Lemma 2 with a
# nonstationary offset and reset tied to the full schedule.
for lam in (16,32,64):
 n=np.arange(-5*lam,5*lam)
 c=-2*np.diff(kernel(np.arange(-5*lam,5*lam+1)/lam))/lam
 D=np.sin(n**2+0.1*n)/16
 A=np.cumsum(D)
 Z=(D@n)%1
 u=np.pad(c*np.exp(4j*np.pi*(Z+A)),(lam,lam))
 U=np.fft.ifft(u)*len(u)
 theta=np.arange(len(u))/len(u)
 for d in (1,2,5,8):
  left=np.mean(abs(U*(1-np.exp(2j*np.pi*d*theta)))**2)
  right=np.sum(abs(np.roll(u,d)-u)**2)
  assert abs(left-right)<1e-12*np.sum(c*c)
print('12 finite Fourier shift identities passed')
