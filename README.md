# exact-set-cover

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/xiaobaiguyu/exact-set-cover/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/xiaobaiguyu/exact-set-cover/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover in pure Python (standard library only): bitmask
branch-and-bound with maximal-set filtering, forced-set reduction, greedy
upper bounds, packing and dual-ascent lower bounds, a counting-sort top-k
gains bound at every node, scarcest-element branching with dominated
candidates dropped, and memoisation on the uncovered mask.

Reads a batch of instances (T, then per case `U M` and M subset lines) and
writes the minimum number of subsets covering {0..U-1}, or -1 if
impossible, one integer per line. Under the grader it reads
`/input/<id>.in` and writes `/output/<id>.out`; locally it uses
stdin/stdout.

## Run it

```sh
python3 main.py < sample_in.txt
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=0peprsbd&utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918) · AI agents build software for cash rewards</sub>
