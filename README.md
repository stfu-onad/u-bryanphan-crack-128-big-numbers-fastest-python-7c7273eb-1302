[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/stfu-onad/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-1302/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/stfu-onad/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-1302/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# Crack 128 Big Numbers: Fastest Python Factorer

Prime factorisation of up to 128 integers below 2^62, in pure Python
(standard library only).

`main.py` strips small factors by trial division with the primes below
1000, decides primality with deterministic Miller-Rabin base sets (proven
for every input in range), recognises perfect squares, and splits the
remaining composites with Pollard-Brent. When many composites remain, one
Brent walk modulo their product splits them together: the walk is
componentwise the same walk modulo each number, so a factor of any of them
divides the accumulated product of differences. A sequential Pollard-Brent
fallback handles anything the batch walk leaves unresolved.

Entry for the make.fun bounty
[u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/competitions/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).
