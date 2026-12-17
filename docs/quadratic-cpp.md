# Testing the two C++ calculations

I recommend testing two changes separately and together. We would
compute the null covariance in C++ and use C++ to evaluate the
quadratic statistic for every assignment. I would keep the sampler,
the rule for retaining scores and the p-value calculations unchanged.

At 1,000 draws, I spent more time computing the covariance in all
24 [timing runs](quadratic-timing.md). At 10,000 draws, I spent more
time evaluating the quadratic in 19 of 24 runs. In the other five runs
I used 5,000 units and outcomes recorded to two decimal places.

## Which answers must agree

The [tests](../dev/riposte-sums/test-quadratic-cpp.R) use a design
in which we treat one of three units in one block and two of four in
another. Two more blocks have fixed treatment. I can check the entire
covariance matrix by averaging products of the centered treated sums
over all $3 \times 6 = 18$ assignments.

I also want to check that C++ preserves ties when we add large
positive and negative terms. For example, with $N = 2^{4600}$,
the quadratic $N(x-y)^2 + x^2$ equals 1 at both $(1,1)$ and
$(-1,-1)$. At $(0,1)$ and $(1,0)$ it equals $N$ and $N+1$.
The two values must remain distinct.

When we exclude a sum from the quadratic, we still use its p-value
in the minimum. For example, we treat one of three units with
outcomes 0, 1 and 3. If we treat the middle unit, we get a mid-p
of $1/6$ for mean rank distance. If we treat the unit with outcome
3, we get $1/6$ for the raw outcome. Only these two assignments
give a minimum that small, so the combined p-value must be $2/3$.

## What I would measure

I would compare the current R calculation with C++ for the covariance
alone, the quadratic alone and both together. Before timing, I would
check which C++ functions each version calls. I would use the same
recorded outcomes and assignments in each comparison. On the laptop
and Koelsch I would time the full two-sided test at 500 and 5,000
units with 1,000 and 10,000 draws. I would also measure peak memory.
I would keep the work in `dev/riposte-sums/` and leave both packages
unchanged.

Jake approved the tests and the comparison. I recorded the
[results](quadratic-cpp-results.md) for both machines.
