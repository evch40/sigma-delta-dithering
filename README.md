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

## Earlier research

The links below identify earlier versions of the analysis, in the order cited in the manuscript.

1. [Original periodic-input analysis](https://github.com/evch40/Math-Research/blob/581e908c8929ea8a1f3b9b88714b3fded5a7c207/periodic-sigma-delta/PeriodicSigmaDelta.pdf) · [Cited version](https://github.com/evch40/Math-Research/blob/032eca7caad59467660a7a4d3441eebd9f495c14/periodic-sigma-delta/PeriodicSigmaDelta.pdf)
2. [First offset note](https://github.com/evch40/Math-Research/blob/c40c5017069b629a02184f0c3a4e0d98ba9ff8a9/sigma-delta-frontier/supplement/offsets/engineering-note.pdf) · [Open-loop offset converse and held-code acquisition](https://github.com/evch40/Math-Research/blob/f98c1a1a2677b4823fc5f3658198eb458de66849/sigma-delta-frontier/supplement/offsets/engineering-note.pdf)
3. [Input swing, comparator headroom and finite records](https://github.com/evch40/Math-Research/blob/f98c1a1a2677b4823fc5f3658198eb458de66849/sigma-delta-frontier/insertion-paper/manuscript.pdf)
4. [Two-level switching and expanded converter analysis](https://github.com/evch40/Math-Research/blob/f98c1a1a2677b4823fc5f3658198eb458de66849/sigma-delta-frontier/engineering-integrated/manuscript.pdf)

The present study examines independent blocks of arbitrary length and the joint choice of draw variance and refresh interval under uncertain gain and additive input noise.
