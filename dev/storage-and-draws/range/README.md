# Choosing how to draw assignments for unequal groups

We compared three fastRI samplers and libcoin at the same treatment
fractions. The [results](../../../docs/sampler-range.md) concern one
treated sum with 10,000 units under complete randomization.

## Repeating the benchmark

We used R 4.6.2, testthat 3.3.2 and libcoin 1.0-13 with one numerical
thread. We activated mambaR461 on Koelsch. We used the same archive of
fastRI 0.0.0.9006 on both machines. We checked every file in R and src
against the working tree. The original archive had SHA256
`197d57176053f737cf571a4b6416a5b220a1b8bfe49a07f2502620d55c0881a7`.
R may include different timestamps when rebuilding.

From the fastRI root, in Bash or zsh, we can use the following commands
on each host. We can copy the laptop archive to Koelsch instead of
rebuilding there.

```sh
set -eu
root="$PWD"
work=$(mktemp -d)
cd "$work"
# Restore the R and C++ files from before cpp_rule in a temporary copy.
mkdir original
tar --exclude='*.o' --exclude='*.so' --exclude='sampler_choice.h' \
    -cf - -C "$root" DESCRIPTION NAMESPACE LICENSE R src man .Rbuildignore |
  tar -xf - -C original
(cd original && patch -p1 < "$root/dev/storage-and-draws/restore-9006.patch")
R CMD build original
cp "$root"/dev/storage-and-draws/range/{build.sh,range.patch,test-range.R,trial.R,time.sh,run.R} .
sh build.sh > build.log 2>&1
sh time.sh > timing.log 2>&1
tail -3 timing.log
echo "$work"
```

On the laptop we also repeated the timings with identical inputs and
the same library. From the working directory above we ran

```sh
mkdir repeat
cp run.R trial.R time.sh build.log repeat/
cd repeat
ln -s ../private private
sh time.sh > timing.log 2>&1
tail -3 timing.log
```

We kept the three files named times.csv here as laptop.csv,
koelsch.csv and laptop-repeat.csv. We saved each timing.log with
the corresponding name ending in -run.txt. We removed trailing spaces.
The following commands in this directory check the saved observations
and regenerate the tables and figure. The last command uses svglite.

```sh
Rscript --vanilla test-analysis.R
Rscript --vanilla test-switch.R
Rscript --vanilla summarize.R
Rscript --vanilla chart.R
```

## Which sampler ran

We used the same [temporary build](range.patch) for all three fastRI
methods. We changed two options only in the temporary library to force
one method at a time in every stratum above 56 units. No one should
install this build as a replacement for fastRI.

| Name in the data | Option in the private copy | How we draw the smaller group |
|---|---|---|
| direct | cpp_smaller | Select one unit at a time without replacement. |
| fair | cpp | Start with independent fair labels for treatment. Switch uniformly chosen units until the count is correct. |
| eighths | cpp_auto | Start with independent marks of probability 3/8 for the smaller group. Correct its size. |
| libcoin | LinStatExpCov | Use individual rows and the scalar greater test. |

At 60% treated we need 40% controls. In our 3/8 sampler we complement
the marked units to get treatment labels before adjusting the count.
We can apply the same corrections to the marks and then complement.
The [tests](test-range.R) implement that second calculation in R.

We timed the [full upper-tail test](trial.R). The outcome scores,
draw counts and seeds match the [earlier study](../README.md#sampled-assignments).
We used 1,000 and 10,000 assignments with each of seeds 901 through
903. We computed the observed sum, drew assignments and computed
their treated sums. We included ties and added the observed assignment
once. For libcoin we included moment calculations and extraction of
the simulated sums. We excluded input preparation, warmup, garbage
collection before each call and verification afterward.

We [rotated the four methods](run.R) within each design and draw count
across seeds. Each method ran in each position 24 times per draw count
over the 32 designs. Each run used a single R process. We compare
methods within a machine because the hardware and load differ.
We report medians in seconds. We rounded elapsed times to the
millisecond resolution of these runs before comparing by seed.

## What we checked

Two agents reviewed the tests before implementation. We compared every
method with a separate reference at every allocation. For all three
fastRI methods we used R to reconstruct the labels. At 56 units we
checked the draws against the unmodified package. At 57 units we
checked the forced methods. We checked interleaved strata and ties
before and after adding a constant to all scores. We confirmed that
the sum of treated scores increased by the number treated without
changing the p-value.

For each timing we saved hashes of the ordered sums and final random
state. We verified that the shorter sequence matched the first 1,000
sums of the longer sequence. We matched each method with itself across
machines. At 40% and 60% we also checked against the [earlier comparison](../three-eighths/README.md).
That comparison omitted the fair method, so we replayed its 10,000
draws for seed 901 from returned labels at both allocations.

## Comparing possible cutoffs

We used the 10,000-draw times from the first run on each machine.
For each design on each machine, we divided the median time of the
chosen method by the lowest median time among the three fastRI
methods. We sought the rule that kept the largest of these 64 ratios
as low as possible. We compared with libcoin separately because we
need a fastRI sampler that can return the treatment labels too.

We considered the methods in this order as the smaller group grew.
First we selected one unit at a time, then we started at 3/8, then
we started at 1/2. We allowed any of the three to be absent.
With 16 percentages we have 17 ways to place the second switch when
we start at 3/8 at 30%, 16 ways if we start at 31%, down to one
when we select units directly throughout. This gives
$17 + 16 + \cdots + 1 = 153$ [rules](rules.csv). The lower and upper
columns give the inclusive limits for the 3/8 start. An upper
limit below the lower limit means we skip that method.

In [summary.csv](summary.csv), chosen is the measured median for
the method we would use. We did not time a new automatic sampler.
The columns ending in faster or tied compare each method with
libcoin over three seeds. We applied the same proposed cutoffs
to 1,000 assignments and the second laptop run. The two draw counts
share the first 1,000 draws. The laptop repeat uses the same draws.

In [work.csv](work.csv) we give expected calls to R's uniform integer
generator per assignment. We adapted the [earlier calculation](../../smaller-group/near-balance/expected.R)
to both starting probabilities. In [analysis.R](analysis.R) we average
over all starting counts. We check that calculation by summing over
the counts visited during corrections. At each count we multiply the
probability of visiting it by the expected proposals needed for the
next switch. The time per call can vary with the range of integers.

