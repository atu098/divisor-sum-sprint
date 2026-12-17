[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/atu098/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/atu098/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fastest-Python entry for the make.fun bounty "Divisor Sum Sprint:
Fastest Python": the sum of all positive divisors of up to 128
integers below 2^62, one exact answer per line.

`main.py` (standard library only) reads the single file in `/input`
(or `$MAKEFUN_INPUT_DIR`) and writes the matching `.out` file to
`/output` (or `$MAKEFUN_OUTPUT_DIR`). It trial-divides by the primes
up to 47, tests the primes from 53 to 1000 with one primorial gcd
(locating a hit by 256-bit chunk gcds), proves primality with
deterministic Miller-Rabin bases for the size (Sinclair's seven
bases below 2^64), splits perfect squares and cubes through their
exact roots with one Fermat step for very close prime pairs, and
splits the remaining composites with Pollard's rho (Brent cycle
search, a gcd every 128 steps, the polynomial constant walking up
on restart). Sigma is the product of the prime-power geometric sums
in exact integer arithmetic, so answers past 2^64 stay correct.

Verified locally against all four public examples in the kit
(byte-identical output), against brute force for every X from 2 to
1999, and on constructed products of known primes, prime powers,
strong pseudoprimes and Carmichael numbers.
