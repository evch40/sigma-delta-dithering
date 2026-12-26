# Reproduction notes

The main script compares six CSV files and three text files against reference outputs. Floating-point comparisons allow a relative tolerance of 1e-8 and an absolute tolerance of 1e-10. An equivalent symmetric maximizing input or a different standard library may cause a comparison to fail. Inspect the reported values before interpreting such differences.

## Manual execution

After installing dependencies, run these commands inside a working copy of src. The expected files are in reference.

~~~text
python diagram.py       Fig. 1, model.pdf
python experiment.py    Fig. 2, performance.pdf and results.csv, seed 431
python block.py         Fig. 3, blocks.pdf and blocks.csv
python check.py         Checks block correlations against direct products
python crosscheck.py    validation.csv, independent simulation, seed 9401
python tone.py          Table II, tones.csv, seed 401
python finite.py        Table III, printed to standard output

~~~

Table I lists analytic rates. All numerical losses are squared errors
multiplied by the squared density. All inputs are synthetic. Last digits
may depend on the math libraries. No commercial simulator is required.
The large arrays in the Fourier inversion can require about 1 GB of RAM.

experiment.py checks a sequential bit recursion with endpoint corrections
against the accumulated-state formula on 98,304 trials. The tolerance is
1e-10 for the unscaled residual. For Fig. 2 the switched design has fixed
spacing 1/8 and continuous seeds. In Table II the switched design instead
uses spacing 1/9, H=16384 and a nine-point reset.

blocks.csv gives the maximizing input on the admissible 1/65536 grid,
the scaled harmonic sum and the bound on the missing harmonics. Symmetry
can give two maximizers. crosscheck.py uses the selected maximizer from
this file. Its z column is the signed deviation in empirical standard
errors, without adjustment for harmonic truncation. For independent
replication change the pseudorandom seeds and expect sampling variation.

finite.py reports numerator, denominator, number of seeds, mean, maximum
and 99th percentile. The table orders the input numerators as 4608,
4653, 4752 with a common denominator of 9216. Modular arithmetic is exact
for the state and digital controller. Filter weights are floating point.

## Fig. 4 and the behavioral simulation
Run in the same working copy of src.

~~~sh

python weights.py
g++ -std=c++17 -O3 -fopenmp stress.cpp -o stress
OMP_NUM_THREADS=4 ./stress < weights.txt > stress.csv
python gain.py
python audit.py
python limits.py
~~~

gain.py writes gain.csv and robust.pdf. It needs stress.csv and block.py.
audit.py reads blocks.csv and gain.csv. The output provided is audit.txt.
enumeration.txt contains the unrounded output of finite.py.

stress.csv columns are tone amplitude, condition, policy, scaled mean, SE,
paired mean difference vs policy 1 and SE of that paired difference.

Policies 0 through 4 are undithered, independent draws, blocks of four,
one held draw, and switched levels. The tested conditions are

~~~
0 ideal
1 leakage 0.001
2 leakage 0.01
3 comparator threshold displacement 0.01
4 dither gain error +0.01
5 input bias +0.0005
6 input noise rms 0.001
7 input noise rms 0.005
8 input noise rms 0.02
9 jitter rms 0.05 sample
10 conditions 1,3,4,5,7,9 combined
11 conditions 2,3,4,5,7,9 combined.
~~~

Trial t uses mt19937_64 with seed 304920+t. Different standard libraries
may implement uniform_int_distribution differently. Run with assertions
enabled. The code checks the post-decision state at every sample.
The switched design in this study has H=4096 and q=9.

gain.csv contains the signed gain error, block length, maximizing grid
point, scaled matched MSE, direct gain penalty, their sum and the harmonic
tail bound. The search interval here is [0.07,0.93]. The maximum uses the
truncated harmonic sum. This range differs from Fig. 3 by design.

## Additional checks for Lemma 2 and Theorem 5
Run python limits.py after gain.py and compare with limits.txt.
The checks cover finite examples of the lag inequalities, the block gain
penalty for every alignment, and the discrete Fourier shift identity.
