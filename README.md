# 128 Big Numbers Divisor Sum: Fastest Python

`main.py` computes sigma(X), the sum of all positive divisors of X, for up
to 128 integers with 2 <= X < 2**62. Python 3.13, standard library only.

Method: trial division by the primes below 1000, a deterministic
Miller-Rabin test (seven bases that decide every n < 2**64), Pollard rho
with Brent's cycle search and restarts over several constants, and sigma
from the prime factorisation as the product of (p**(e+1) - 1) / (p - 1).

The program reads the test case from `MAKEFUN_INPUT_DIR` (or `/input`) and
writes the answers to `MAKEFUN_OUTPUT_DIR` (or `/output`); standard input
is only used for local testing.
