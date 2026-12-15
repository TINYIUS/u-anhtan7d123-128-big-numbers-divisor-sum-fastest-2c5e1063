# 128 Big Numbers Divisor Sum: Fastest Python

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/TINYIUS/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/rank.svg)](https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/TINYIUS/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/reward.svg)](https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Sum of all positive divisors for up to 128 integers below 2^62, in pure
Python (standard library only). Each number is factored first: primes
below 1000 are stripped with one primorial gcd, primality is decided by
a deterministic Miller-Rabin test proven below 2^64, perfect squares are
split with an integer square root, and remaining composites go to
Pollard's rho in Brent's form with batched gcds and seeded restarts.
The divisor sum follows from the factorization in exact integers.
