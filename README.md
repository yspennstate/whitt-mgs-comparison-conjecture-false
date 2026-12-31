# A counterexample to Whitt's comparison conjecture for the M/G/s queue

Yitzchak Shmalo

`main.tex` is the paper.

Whitt conjectured in 1983 (Operations Research Letters 2, 203-209, Conjecture 1.1) that in an M/G/s queue the
stationary waiting time increases stochastically when the service-time distribution increases in the increasing convex
order. The paper shows that this is false for every s >= 2. For service times with finite variance, in light traffic the probability of delay is
(lambda m)^s / factorial(s) times 1 - lambda (m - J) + o(lambda), where m is the mean service time and J is the expected
minimum of a service time and the gap between the two smallest of s equilibrium residual service times. For two servers and arrival
rate 11/10 there are two mixtures of two exponential laws, ordered in the convex order, whose delay probabilities are
in the opposite order.

`code/check.py` proves the bounds of the explicit two-server theorem in rational arithmetic, compares the light-traffic
expansion with exact finite-chain values for one mixture, and computes J for Erlang service. It needs Python 3 and the
standard library only, and runs in under a minute:

    python code/check.py

Build the paper with `tectonic main.tex` or `pdflatex main.tex` (run twice).
