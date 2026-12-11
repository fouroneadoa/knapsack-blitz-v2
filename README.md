# Knapsack Blitz — exact solver

[![make.fun competition](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/fouroneadoa/knapsack-blitz-v2/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/fouroneadoa/knapsack-blitz-v2/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in pure Python 3.13 (standard library only),
built for the make.fun bounty
[0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).

Per case it drops unusable items, answers directly when everything fits,
sorts by value/weight ratio and fixes every item whose reduced-cost
penalty exceeds the LP gap. The remaining core around the break item is
solved by the exact method that fits its shape: packed-lane (SWAR) DP over
capacities, DP over values, meet-in-the-middle, or branch-and-bound with a
fractional-knapsack bound. Large cases with small capacity are aggregated
per weight before solving.
