# Could conduct_ri() accept assignments in batches?

I propose an optional argument to conduct_ri() for researchers who
supply a custom test statistic and want to limit memory use. Today
they can supply a matrix with one column per assignment. Could they
also supply a function that returns successive matrices?

## How the calculation would work

The caller would supply a randomizr declaration and a function that
returns up to the requested number of assignments on each call. For
example, fastRI could draw 1,000 assignments at a time for a test with
10,000 draws. Other generators could use the same interface. We would
need no new dependency in ri2.

I would start with deterministic custom statistics for two-arm designs
with a fixed treated count overall or within each block. The caller
would be responsible for sampling from the declared design. We could
check the dimensions, treatment labels and treated counts. Those
checks alone cannot establish the sampling probabilities.

In ri2 we would compute the observed statistic once, impute outcomes
under the sharp hypothesis as usual and apply the user's statistic to
each column. We would keep the simulated statistics in order and
discard each assignment matrix after scoring it. We would return the
usual ri2 object for summary() and plot(). A short final batch would
contribute one statistic per draw.

I would reject simultaneous inputs of a full matrix and a generator.
I would leave existing calls, including exact enumeration, unchanged.

## Laptop comparison

I tried this outside ri2 using the existing declaration and
permutation_matrix arguments. I used the jwbowers/ri2 checkout at
af0c7ea, version 0.5.1. I called conduct_ri() separately for each
batch and combined the simulated statistics before computing the
p-value. Both methods used the same fastRI assignments.

I tested the sharp null of no effect with a difference in medians.
I assigned 500 of 1,000 units to treatment, either across the whole
study or with 25 treated in each of 20 blocks of 50. I measured the
following medians over three seeds for 10,000 draws.

| Design | One matrix | Ten batches of 1,000 |
| --- | ---: | ---: |
| Complete | 2.813 s / 359 MiB | 2.872 s / 239 MiB |
| Blocked | 3.155 s / 360 MiB | 3.274 s / 237 MiB |

Batching reduced peak resident memory by about a third in both designs.
It took slightly longer. I also tested 1,000 draws in batches of 333
so the last batch contained just one draw. Across both draw counts,
all simulated statistics, upper, lower and two-sided p-values and
final random number states agreed for every seed. In a separate comparison with 10,000
draws and 25 treated per block of 50, the full test took 1.805 seconds
with randomizr and 1.561 with fastRI in R. I supplied integer matrices
in both cases. With its usual double matrix fastRI took 3.217 seconds.
I would preserve treatment labels and use integer columns for binary
integer assignments.

Would you be open to a pull request for this optional input to the
custom statistic interface?
