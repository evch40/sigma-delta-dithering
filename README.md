# Fundamental Limits of Input Dithering in First-Order Sigma–Delta Modulation

Evyavan Choudhary · Georgia Institute of Technology

This package reproduces the numerical experiments for a first-order one-bit modulator with a fixed reconstruction filter. It compares refresh intervals, voltage resolution, and sensitivity to imperfect subtraction. All inputs are synthetic.

## Reproduce the results

Use Python 3.12, NumPy, Matplotlib and a C++17 compiler with OpenMP. The reference run used Linux and g++ 14.2. From the repository root, run

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
~~~

The script builds in a new [local working directory](#outputs) named `run`. For another run use `python reproduce.py run2`. The reference files remain unchanged. Allow about 1 GB of memory for numerical Fourier inversion. No device data, proprietary libraries or circuit simulator are required.

## Outputs

| Manuscript | Calculation | Reference output |
| --- | --- | --- |
| Fig. 1 | [Converter diagram](src/diagram.py) | model.pdf generated locally |
| Fig. 2 | [State and bit recursions](src/experiment.py) | [Density sweep](reference/results.csv) |
| Fig. 3 | [Block covariance](src/block.py) and [Monte Carlo check](src/crosscheck.py) | [Grid maxima](reference/blocks.csv) and [validation](reference/validation.csv) |
| Table II | [Time-varying inputs](src/tone.py) | [Tone errors](reference/tones.csv) |
| Table III | [Finite-seed enumeration](src/finite.py) | [Exact seed counts and losses](reference/enumeration.txt) |
| Fig. 4 | [Gain sweep](src/gain.py) and [bitstream simulation](src/stress.cpp) | [Gain penalties](reference/gain.csv) and [stress tests](reference/stress.csv) |

Table I states analytic rates. The [numerical checks](src/audit.py) and [short-lag and gain checks](src/limits.py) test finite identities. They do not establish the asymptotic bounds. See the [reproduction notes](REPRODUCTION.md) for seeds, assumptions and column definitions.

## Related work

The earlier research draft [Where Dither Enters a One-Bit Converter: Input Rails, Threshold Headroom, and Finite-Record Error](https://github.com/evch40/Math-Research/blob/f98c1a1a2677b4823fc5f3658198eb458de66849/sigma-delta-frontier/engineering-integrated/manuscript.pdf) is cited as reference [15] in the manuscript. It compares a single offset held throughout a recording with an offset refreshed at every sample. The present study treats all intermediate refresh intervals and optimizes both the interval and the draw variance under gain uncertainty and additive input noise.
