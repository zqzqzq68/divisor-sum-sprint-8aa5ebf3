# divisor-sum-sprint-8aa5ebf3

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/zqzqzq68/divisor-sum-sprint-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/zqzqzq68/divisor-sum-sprint-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fast divisor-sum program for integers below 2^62: small factors are stripped with one gcd against the product of the primes up to 100, primality is decided by a deterministic seven-base Miller-Rabin test for 64-bit integers (fewer bases below proven thresholds), perfect squares and cubes are shortcut, and the rest is split by Pollard's rho with Brent's cycle search and batched gcds. Sigma is then the product of (p^(e+1) - 1) / (p - 1) over prime powers. It reads the single `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`); with no input file mounted it falls back to standard input and output for local use.

## Run it

```sh
python3 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
