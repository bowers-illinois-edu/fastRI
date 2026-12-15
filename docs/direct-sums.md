# Direct sums and assignment matrices

I kept both options in dev/outcome-tests/. For a treated sum we can
use direct_batches(). For other statistics we can use subset_batches()
to get the treatment vectors. The README.md in that directory shows
how to compute a difference in medians on the same draws. Both
prototypes used a 56-unit limit at the time of this experiment.
The [current prototypes](complete-sampler.md) also handle larger blocks.

## Why the p-value changed

We treat one member of each of three pairs. Both members of pair 1
have outcome 0.3, both in pair 2 have 0.2 and both in pair 3 have 0.1.
All eight assignments give the same treated sum. The upper-tail
p-value is 1.

I put the observed treated units in reverse order by pair in the data.
R added the observed outcomes in row order. Our prototype added
simulated outcomes in pair order. R stored slightly different results.

```r
print(c((0.1 + 0.2) + 0.3, (0.3 + 0.2) + 0.1), digits = 17)
# 0.60000000000000009 0.59999999999999998
```

We excluded all 1,000 draws from the upper tail, so the p-value was
(0 + 1)/(1000 + 1). We now use the same C++ function to add both
sums in block order. The p-value is (1000 + 1)/(1000 + 1) = 1.

To check that we still distinguish smaller sums, I lowered one
control outcome by 2^-40. Only draws treating its partner should
tie the observed sum. With seed 901 I found 514 such draws in the
assignment matrix. Direct summation gave the expected p-value of
(514 + 1)/(1000 + 1). These two examples do not establish that
different combinations of decimal outcomes always tie correctly.

## Timings after the fix

I timed the full upper-tail test with one simulated normal outcome
and 25 treated per block of 50. R now compiles our C++ with -O2 on
the laptop. I used the installed libcoin 1.0-13. Entries are median
seconds over seeds 901, 902 and 903. Each method ran first once.

| Units | Draws | fastRI with matrices | fastRI direct sums | libcoin |
| ---: | ---: | ---: | ---: | ---: |
| 10,000 | 1,000 | 0.037 | 0.017 | 0.057 |
| 10,000 | 10,000 | 0.337 | 0.165 | 0.568 |
| 100,000 | 1,000 | 0.345 | 0.175 | 0.577 |
| 100,000 | 10,000 | 3.448 | 1.691 | 5.733 |

For the largest study, 5.733 / 1.691 = 3.39. The matrix timing
includes computing the treated sums with crossprod(). The two
fastRI prototypes agreed on every upper-tail comparison. libcoin
uses different draws and a different Monte Carlo p-value convention.

When I repeated the largest comparison with both methods built from
source at -O2, I measured 1.699 seconds with direct sums, 3.475 with
matrices and 5.771 with libcoin. The raw times are in
dev/outcome-tests/direct-fixed-laptop.csv and direct-fixed-O2.csv.

I ran the package and prototype tests without errors. The package
check reported zero errors, warnings or notes. It excludes dev/.
See docs/decimal-ties.md for examples where different combinations
of outcomes give the same treated sum.
