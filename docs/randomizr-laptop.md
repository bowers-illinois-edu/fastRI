# Which assignment matrices should fastRI give ri2?

These timings predate the integer option and the large-block prototype.
See `docs/benchmark-machines.md` for both machines with the new code.

I recommend offering integer matrices for ri2. Our R functions drew
assignments faster than randomizr in these experiments. With the
double matrices that fastRI returns today, ri2 took longer to finish
all six tests. Converting the same zeros and ones to integers reversed
the comparison, even including the conversion time.

## Full test with a difference in medians

I tested the sharp null of no effects on 1,000 units. I assigned
500 to treatment in three ways. Under complete randomization I selected
500 from all units. Under blocked randomization I selected 25 in each
of 20 blocks of 50. In 500 pairs I selected one member of each pair.

The entries are median elapsed seconds over seeds 701, 702 and 703.
I timed generation of one full matrix through the upper-tail p-value
with the local ri2 0.5.1 checkout at af0c7ea. I gave ri2 integer
matrices in all three columns. I included the conversion time for
both fastRI methods. randomizr 2.0.1 already returned integers.

| Design | Draws | randomizr | fastRI in R | fastRI C++ prototype |
| --- | ---: | ---: | ---: | ---: |
| Complete | 1,000 | 0.148 | 0.108 | unavailable |
| Blocks of 50 | 1,000 | 0.171 | 0.148 | 0.096 |
| Pairs | 1,000 | 0.169 | 0.098 | 0.097 |
| Complete | 10,000 | 1.541 | 1.157 | unavailable |
| Blocks of 50 | 10,000 | 1.805 | 1.561 | 0.964 |
| Pairs | 10,000 | 1.618 | 1.037 | 0.986 |

The prototype accepts blocks of at most 56 units. For blocks of 50
and 10,000 draws, preparing the matrix alone took 0.834 seconds with
randomizr, 0.549 with fastRI in R and 0.025 with the prototype.
We still applied the same R function to every assignment in ri2.

## Why the storage type mattered

In a separate run at 10,000 draws with blocks of 50, the complete
test took 3.217 seconds with the usual fastRI double matrix and 1.859
with randomizr's integer matrix.

I then timed ri2 on identical assignments stored both ways. For
1,000 draws under complete randomization, ri2 took 0.255 seconds
with doubles and 0.091 with integers after generation. In
`switching_equation()`, ri2 uses `match()` to look up each unit's
potential outcome by treatment label. That lookup alone took 0.190
and 0.029 seconds respectively. With imputation omitted under the
zero-effect hypothesis, I measured 0.049 and 0.051 seconds. The
simulated statistics agreed in all four calculations.

The two storage runs gave the same p-value for every combination of
generator, design, draw count and seed. Different generators can
produce different assignments for the same seed. I checked every
block count. In the integer run I independently recomputed every
difference in medians and upper-tail p-value.

This comparison covers one custom statistic with binary numeric
labels. We have yet to time other statistics or the formula interface.
The code, raw measurements and medians are in dev/ri2-benchmark/.
The proposed public interface is in docs/assignment-interface.md.
