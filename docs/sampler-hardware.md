# Choosing a sampler for the design and computer

I would keep `cpp_rule` as an option with fixed cutoffs. When the
smaller group is near 32% and the stratum size just exceeds a power
of two, I would also time `cpp_smaller`. For blocked designs I would use the number of randomized
units in each stratum, counting clusters if we randomized clusters.
I would record the sampler with the seed. Changing methods can change the draws.

## What changed when we added one unit?

We held the number treated at 330. Both 330/1024 and 330/1025
are between 32% and 43%, so `cpp_rule` starts at 3/8 in both
designs. With `cpp_smaller` we select 330 units one at a time.
On both machines adding one unit changed which method finished first.

We timed 10,000 assignments with one treated sum per assignment.
Entries are median milliseconds over three seeds. We timed the
[three methods separately](../dev/storage-and-draws/boundary/summary.csv).

| Computer | Units | Direct | Start at 3/8 | Start at 1/2 |
|---|---:|---:|---:|---:|
| Laptop | 1,024 | 45 | 41 | 93 |
| Laptop | 1,025 | 45 | 76 | 192 |
| Koelsch | 1,024 | 192 | 170 | 294 |
| Koelsch | 1,025 | 196 | 224 | 446 |

When fastRI asks [R](https://github.com/wch/r-source/blob/trunk/src/main/RNG.c#L848-L872)
to choose one of 1,024 units, R keeps ten random bits. All 1,024
values work. For 1,025 units R keeps eleven bits. Of the 2,048
possible values, R rejects 1,023 and tries again.

During direct selection we have only 1,024 choices left after the
first draw. When we correct initial marks, we ask R to choose from
all 1,025 units every time. Even after R returns a unit, we may
have to ask again if we cannot switch its label.

## Can we use timings on one design to predict another?

We used 410 treated to estimate how much longer each computer took
when R had to retry. With the 1/2 start, going from 1,024 to 1,025
units increased the time for one sum from 56 to 104 milliseconds
on the laptop. On Koelsch the time went from 179 to 254 milliseconds.
We attribute the whole increase to retries as an approximation.

At 1,025 units we expect 227.97 proposals per assignment for the
1/2 start with 410 treated. For the 3/8 start with 330 treated
we expect 155.29. Each proposal needs $2048/1025-1=1023/1025$
extra attempts on average. This factor cancels when we take the
ratio for two starts. If each retry takes the same time for both
starts on that machine for that task, we can multiply the extra
time by the ratio of [expected proposals](../dev/storage-and-draws/boundary/expected.csv).
Then we add it to the measured time at 1,024 units for 330 treated.

| Computer | Estimated milliseconds at 1,025 | Measured |
|---|---:|---:|
| Laptop | $41+(104-56)(155.29/227.97)=73.7$ | 76 |
| Koelsch | $170+(254-179)(155.29/227.97)=221.1$ | 224 |

We repeated this calculation for both starts. For direct selection
we used the time at 1,024 unchanged. We estimated each time separately
for returning labels, one sum or three sums on each computer.

At 1,025 units we compared 320, 330, 440 and 451 treated.
In $4(3)(2)=24$ comparisons we [picked the fastest method](../dev/storage-and-draws/boundary/comparison.csv)
24 times. The fixed cutoffs picked it 15 times. For each machine
and count the same method won all three tasks. We have tested
only four other counts at one boundary. We developed this
calculation after seeing the timings. We have yet to test the
prediction on new strata.

With 451 treated and one sum the laptop took 61 milliseconds
at 3/8 versus 64 at 1/2. Koelsch took 188 versus 164. The laptop
difference was small. Koelsch had a load average near 40. We cannot
attribute the difference between computers to the processors alone.

## Counting the work inside R

For $s$ choices let $b=\lceil\log_2 s\rceil$. In `rbits()` R takes
one 16-bit chunk from each call to `unif_rand()`. R includes the
iteration that starts at bit $b$ if $b$ is a multiple of 16.
With independent uniform bits the expected number of calls
to `unif_rand()` per selected integer is

$$
U(s) = (1+\lfloor b/16\rfloor) 2^b/s.
$$

For a stratum of $n>56$ units with both groups present let $m$
be the size of the smaller arm. Direct selection needs $\sum_{s=n-m+1}^n U(s)$ calls on average.
For the two other methods, we add the calls to mark units to the
calls to correct the count. Each 30-bit integer needs two calls.
We use three such integers per group of up to 30 units at 3/8
or one at 1/2. In the [earlier calculation](sampler-switching.md)
we derived the expected number of proposals $A_q(n,m)$ after
marking each unit independently with probability $q$.

| Start | Expected calls to `unif_rand()` |
|---|---:|
| 3/8 | $6\lceil n/30\rceil + A_{3/8}(n,m)U(n)$ |
| 1/2 | $2\lceil n/30\rceil + A_{1/2}(n,m)U(n)$ |

With 410 treated, 1,024 and 1,025 units each need 35 groups. At 1,024 units the
3/8 start needs about $6(35)+43.40=253.40$ calls. At 1,025 it
needs about $6(35)+42.85(2048/1025)=295.6$. For 1/2 the
corresponding predictions are $2(35)+226.75=296.75$ and
$2(35)+227.97(2048/1025)$, about 525.5.

We kept all the [scripts and timings](../dev/storage-and-draws/boundary/README.md).
The three methods give the same uniform distribution over assignments.
For the experiment we could force each method in a private build.
The public option chooses the method from the stratum size and treated
count alone. A prediction for a new machine still requires timings on
that machine.

We [tested this calculation at 2,049 units](sampler-2049.md).
Both machines verified the saved predictions before we measured
the four remaining treated counts.
