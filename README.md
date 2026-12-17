# divisor-sum-sprint

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ascsy/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ascsy/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fast exact divisor sums sigma(X) for up to 128 integers below 2^62 in Python. Factors of 2 come from the trailing-zero count, one gcd against the primorial of the odd primes under 1000 reveals every small prime factor at once, deterministic Miller-Rabin below 2^64 judges primality (strong pseudoprimes included), an exact square check splits perfect squares instantly, and the remaining composites are split by Pollard-Brent rho packed CRT-style: one polynomial loop modulo the product of a few moduli advances several factorizations at once, with batched gcd and per-component factor extraction. Reads `/input/<id>.in`, writes one divisor sum per line to `/output/<id>.out`.

## Run it

```sh
python3 main.py
```

Verified against the kit's four public examples, every integer from 2 to 1999 against brute force, known strong pseudoprimes and Carmichael numbers, prime powers, random constructed factorizations, and a stress batch of hard semiprimes near 2^31.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
