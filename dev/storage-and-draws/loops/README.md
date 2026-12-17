# Choosing the row generator before correcting marks

We [compared](../../../docs/loop-timing.md) three builds on the
same 22 designs and seeds as in the [previous study](../corrections/README.md).
We timed the whole upper-tail test with 10,000 assignments.
We left the original package (baseline) and previous private build
(switch) unchanged. With loops we used the same rule as switch.
We moved the choice between R and the 15-bit conversion outside
the correction loop. The template in loops.patch uses the same
code to add and remove marks in both versions.

## Repeat the comparison

On each computer follow the [previous instructions](../corrections/README.md)
through the timing run. The previous times.csv supplies independent
checks of the ordered sums and final R random states. In the same
Bash or zsh session run

```sh
set -eu
mkdir loops
cd loops
cp "$dev"/loops/{loops.patch,build.sh,test-loops.R,test-times.R,time.sh,report.R} .
sh build.sh >build.log 2>&1
grep '^finished tests' build.log
sh time.sh >timing.log 2>&1
grep '^finished timings' timing.log
```

We compared the sources, checked that the three shared libraries
had distinct hashes and checked the library path for each process.
The script time.sh reuses the previous experiment's timer and seed
rotation. We substituted loops for the earlier candidate. For each
build we used a separate R process per seed. Each build occupied
each of the three positions once.

On the laptop we used objdump -dr --demangle on the two
assignment_batch.o files. On Koelsch we used objdump -drC.
In sample_block for Sums we followed the jump after an ineligible
proposal. In switch we found another check of the sign of the
cutoff on that path. In loops we found the return to the selected
draw without the sign check. Other changes to the compiled code
can also affect timings.

## Reproduce the summary

Save each times.csv as laptop.csv or koelsch.csv in the same folder
as report.R. Run the following command there or in this directory
to reproduce the summary from our saved timings.

```sh
Rscript --vanilla report.R
```

In summary.csv, current, single and separate give median milliseconds
for baseline, switch and loops. The clock column distinguishes elapsed
from processor time. The saved column subtracts separate from single.
The vs_current column subtracts separate from current. Positive means
the separate loops took less time. Wins and ties compare loops with
switch at each seed. We round to milliseconds before comparing.

