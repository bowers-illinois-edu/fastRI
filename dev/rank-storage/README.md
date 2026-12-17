# Storage for exact tails with rank scores from three packages

I would keep both methods. With 233 teachers in seven sites we
computed each exact upper tail faster with the smaller arrays.
At a single site we sometimes computed a tail faster with the map
even when the arrays fit in memory.

## Where the choice mattered

We used the Electric Circuits study from CMRSS. We compared teachers
in any treatment group with controls. We fixed the number treated
at each site. We used gains in test scores for the full study.
At sites S4 and S5 we also used the pretest to see how the same
storage choices worked with less extreme observed sums.

We timed one exact p-value from fixed scores. We included the
time to remove common spacing and allocate storage. We excluded
the time to construct scores. We did not time combined tests or
confidence intervals.

We ran eight rounds in each of two R sessions per machine. We
alternated which method ran first. Each cell below gives the
speedup in the first session and then in the second. We divided
the slower median time by the faster one within each session.
Other jobs ran on Koelsch. Absolute times there sometimes changed
by a factor of two between sessions.

| Scores and outcome | Faster method | Laptop | Koelsch |
|---|---|---:|---:|
| CMRSS Wilcoxon, all gains | Arrays | 10.16x, 10.06x | 4.97x, 4.95x |
| riposte midranks, all gains | Arrays | 1.90x, 1.87x | 1.58x, 1.41x |
| CMRSS polynomial, parameter 4, S4 pretest | Map | 2.79x, 2.70x | 4.68x, 3.89x |
| RIQITE Stephenson, parameter 6, S4 pretest | Map | 1.62x, 1.55x | 2.44x, 2.40x |

For the full Wilcoxon calculation on the laptop we needed 126,096
bytes for two arrays. With the map we tracked up to 1,958
combinations of treated count and partial sum at once. For the
RIQITE example in the table the arrays needed 1,154,608 bytes.
With the map we tracked at most three combinations. We measured
the space for the two arrays only. We did not measure map memory.

## How often the choice mattered

With a 16 MiB limit we could use both methods in 51 of 55 cases.
After timing we counted cases with at least a 1.10x speedup in
all four runs. We found eight for arrays and five for the map.
In the other 38 cases neither method consistently met that cutoff.
We reused the same study for 54 cases, so these counts cannot
tell us how often researchers will see such gains in other studies.

For three riposte polynomial cases with parameter 7 and the
RIQITE example with 60 people, only the map fit. At 2 MiB the
arrays fit in 50 cases on the laptop and 47 on Koelsch. Each
entry occupied 8 bytes on the laptop and 16 on Koelsch.

## What we held fixed

We used both rank representations from riposte's default set
and selected polynomial scores. We used CMRSS Wilcoxon, polynomial,
Stephenson, Ramp and TopCount scores. We used RIQITE Wilcoxon and
Stephenson scores. We included only scores that we could express
as whole numbers using one positive multiplier across sites.
Many of CMRSS's default polynomial parameters are fractional.
We did not round those scores to include them here.

We kept ties in the upper tail. The packages differ in how they
rank tied outcomes. At S5 treated teachers come first in the data.
RIQITE assigns the earlier row the lower rank, as does CMRSS
in the functions we used. For gains at S5, the resulting Wilcoxon
p-value was 12/5005. With riposte's average ranks it was 8/5005.
These are probabilities for the fixed rank vectors. With either
storage method every p-value agreed with the independent calculation
to within 1e-11 relative error.

The [reproduction instructions](REPRODUCE.md) identify the
package versions and [timings](medians.csv). I would compare
the smaller arrays with fastRI's existing full arrays on these
same cases before changing the package.
