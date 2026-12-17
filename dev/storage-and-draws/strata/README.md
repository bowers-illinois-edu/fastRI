# Does the 32% through 43% rule work in smaller strata?

We timed the [proposed cutoffs](../../../docs/sampler-range.md) without
re-estimating them. We then asked how much time we could save by choosing
different cutoffs for each stratum size. We report the
[results](../../../docs/sampler-strata.md) for one upper-tail test of
the treated sum.

## Reproduction

We used R 4.6.2, testthat 3.3.2, libcoin 1.0-13 and the same
fastRI 0.0.0.9006 source archive as in the [earlier study](../range/README.md).
We compared the files in R and src against that archive. For Koelsch
we used mambaR461. The following commands in Bash or zsh start from
the fastRI root. We can use a copy of the laptop archive on Koelsch.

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
base="$root/dev/storage-and-draws"
cp "$base"/strata/{build.sh,strata.patch,test-strata.R,study.R,time.sh,run.R} .
sed -n '/^one_draw <- function/,/^}/p' "$base/range/test-range.R" > reference.R
sh build.sh > build.log 2>&1
sh time.sh > timing.log 2>&1
tail -4 timing.log
echo "$work"
```

We repeated the laptop run with the same seeds and library to check
timing variation near the lower cutoff. From the work directory we ran

```sh
mkdir repeat
cp time.sh run.R study.R build.log repeat/
cd repeat
ln -s ../private private
sh time.sh > timing.log 2>&1
```

We saved the times.csv files as laptop.csv, koelsch.csv and laptop-repeat.csv.
We saved the logs as laptop-run.txt, koelsch-run.txt and laptop-repeat-run.txt
after stripping trailing spaces. In this directory we checked the results and reproduced
the tables and graph with the following commands. Only the graph needs
svglite. The analysis uses the previous study's switch.R and the files
for the earlier mixed experiment in ../three-eighths.

```sh
Rscript --vanilla test-summary.R
Rscript --vanilla summarize.R
Rscript --vanilla chart.R
```

## Designs

For each design we drew independent assignments within strata,
conditional on each observed treated count. In 116 designs we held
both stratum size and the treated count constant across strata.

| Units per stratum | Strata | Total units | Units in smaller arm per stratum |
|---:|---:|---:|---|
| 60 | 16 | 960 | 18 through 27 in steps of 1 |
| 100 | 10 | 1,000 | 30 through 45 in steps of 1 |
| 500 | 2 | 1,000 | 150 through 225 in steps of 5 |
| 1,000 | 2 | 2,000 | 300 through 450 in steps of 10 |

We tested each count with either arm smaller, giving us
$2(10 + 16 + 16 + 16) = 116$ designs. We kept at least two strata
of each size. We compare times within a design because totals vary.

The other three designs let us test the automatic choice separately
in each stratum. In the first we repeated the [previous study](../README.md#sampled-assignments)
with 140 strata and 10,000 units. In each of the other two we
interleaved rows from nine strata with a total of 3,322 units.

| Design | Pair | Two of 60 | Two of 100 | Two of 500 | Two of 1,000 |
|---|---:|---|---|---|---|
| Inside the interval, interior | 1 | 24, 36 | 37, 63 | 190, 310 | 400, 600 |
| Near the cutoffs, boundary | 1 | 19, 34 | 32, 57 | 159, 284 | 319, 569 |

Each entry gives the treated count in each stratum.
In the boundary design
we chose the smaller counts deliberately near 32% or 43%. With
60 units, 19/60 is below 32% and 26/60 is above 43%. Rounding
to whole percentages would change both choices.

## Methods and timing

We tested a [private patch](strata.patch) in a separate library.
These sampler names apply only in that build. We drew the pairs
first for every C++ method. We kept the existing method for strata
of at most 56 units other than pairs.

| Name in the CSV | Private option | For larger strata in the study |
|---|---|---|
| current | cpp_auto | Use fair labels from 45% through 55% treated. Otherwise select members of the smaller arm directly. |
| direct | cpp_smaller | Select members of the smaller arm directly. |
| eighths | cpp_pairs | Start the smaller arm at 3/8 and correct the count. |
| fair | cpp | Start treatment at 1/2 and correct the count. |
| rule | cpp_rule | Select directly below 32% in the smaller arm. Start at 3/8 from 32% through 43% inclusive. Start at 1/2 above 43%. |
| libcoin | LinStatExpCov | Supply individual rows and a factor for the strata. |

We timed [the complete test](study.R) with integer scores in -2:2
from seed 63. We computed the observed sum and the simulated sums.
We counted ties and added the observed assignment once. For libcoin
we included moment calculations and extraction of simulated sums.
We excluded input preparation, a warmup and verification. We
[rotated the order](run.R) so every method occupied every position
once over three seeds and two draw counts in each design. We ran
one R process with one numerical thread per machine.

## Checks

Two agents reviewed the tests before implementation. In
[test-strata.R](test-strata.R) we reconstructed the labels from
the R random draws for every design. We checked batches, the
correspondence between labels and multiple score columns, the
boundary at 56 units and both cutoffs. In a separate check we
added a different constant to the scores in each stratum. Holding
each treated count fixed shifts every treated sum by the same
amount. We checked the resulting ties and p-values for all methods.

For each method and seed we compared the ordered sums and final
random state on the two machines. We checked that the 1,000 sums
matched the first 1,000 of the longer run. For equal strata we
compared each automatic choice with the method it should use.
In the interior design we compared the proposed rule with eighths.
In the previous design we compared current, rule and libcoin against
the earlier results. We replayed all 10,000 draws at seed 901 for
the proposed rule in each mixed design and checked every stratum
count and treated sum.

## Reading the results

In [summary.csv](summary.csv) all six times are medians in seconds
over seeds 901 through 903. The faster and tied columns compare
the rule with libcoin by seed. The columns ending in current
compare the rule with the existing sampler. We rounded elapsed
times to the millisecond resolution of the two systems.

In [by-width.csv](by-width.csv) we count the allocations for which
the median time for the rule was lower than or equal to each
comparison time. For best, worst and mean_ratio we use the measured
time of the method the rule selected. Those separate calls reproduce
the same draws but may take different amounts of time. We divide
the time of the selected method by the lowest time of the three
fixed methods. The best column counts ratios of one.

In [changed.csv](changed.csv) we restrict the comparison to the
92 designs where the two automatic options differ. With 16 strata
of 60 units we include both arms at smaller counts of 20 through 26.
At each other size we include both arms from 32% through 44%.
This gives $2(7 + 3(13)) = 92$ designs. Faster and slower refer to
the proposed rule compared with the current cpp_auto.

In [rules.csv](rules.csv) we repeated the earlier comparison of
153 cutoff pairs for each size at 10,000 assignments. We kept
the calculations separate from the timings of the proposed rule.
In [common.csv](common.csv) we compared the same cutoffs across
all four sizes together. For each candidate we computed the largest
and the mean ratio over the 232 comparisons. We minimized the largest
ratio to the fastest fixed fastRI method. We broke ties by preferring
the lowest mean ratio across the 232 comparisons. We used only
the first run from each machine in both tables. Several cutoffs
can produce identical choices. In 60 units, lower
cutoffs of 32% and 33% both select 20 as the first count for 3/8.
Upper cutoffs of 42% and 43% both end at 25.
