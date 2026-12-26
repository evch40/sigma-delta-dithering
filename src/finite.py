"""Enumerate all finite seeds with integer accumulator arithmetic."""
import numpy as np
from experiment import kernel
L,H,q=32,256,9
n=np.arange(-12*L,12*L+1)
c=-2*np.diff(kernel(n/L))/L
# One common denominator for x=1/2+5/(32 L), reset and half spacing.
B=32*L*q
x=B//2+5*q
U=np.arange(H)[:,None]
for test in [x,B//2,B//2+9*16]:
    values=[]
    for a in range(H):
        K=(U+a*n[:-1])//H
        r=(test*n[:-1]+(B//(2*q))*(2*K-n[:-1]))%B
        for j in range(q):
            v=(r+j*(B//q))%B
            values.append(((v/B-.5)@c*L)**2)
    y=np.concatenate(values)
    print(test,B,y.size,y.mean(),y.max(),np.quantile(y,.99))
