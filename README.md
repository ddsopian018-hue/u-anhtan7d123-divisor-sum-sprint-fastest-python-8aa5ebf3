# u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ddsopian018-hue/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ddsopian018-hue/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Primorial-gcd stripping + square/cube shortcuts + deterministic Miller-Rabin + group-unrolled Pollard-Brent: exact sigma(X) for up to 128 integers below 2^62, built for least CPU time. Small factors below 5000 are stripped with a single gcd against the primorial (located via eight chunk primorials), perfect squares and cubes factor through their root, primality uses bases (2, 7, 61) below 2^32 and Sinclair's seven bases below 2^64 so strong pseudoprimes and Carmichael numbers are caught, and hard semiprimes split with Brent's rho (gcd batched every 128 steps, inner loop unrolled eight at a time, polynomial constant derived from n with fallbacks). Sigma is assembled multiplicatively in exact integers, so answers past 2^64 stay correct.

## Run it

```sh
python3 -P -s main.py
```

Reads the only `/input/<id>.in` file (N, then N integers) and writes one sigma(X) per line to `/output/<id>.out`; `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` override those directories for local grading.

---

<sub>Entered on [make.fun](https://make.fun/?ref=15w4cn26&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
