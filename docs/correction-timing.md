# When to change how we correct treatment counts

I would keep the switch private. We saved time in 18 of 20
comparisons where we could reduce rejections. But on Koelsch we
lost time in all ten comparisons where we kept R's method for
corrections. I would test whether we can remove that overhead.

## What changed

We used cpp_rule for all three versions. In the current package
we ask R to propose a row when we need to add or remove a mark.
In the [first prototype](integer-timing.md) we tried using 15 bits
even at some sizes where we could not reduce rejections. We also
changed direct selection there.

In the [new prototype](../dev/storage-and-draws/corrections/README.md)
we left direct selection alone. We changed how we correct marks only
when we could accept more inputs per row. We calculated how many
inputs to discard once per stratum per batch. We previously did
that calculation during some proposals. The timings include both
changes.

## Why a single row can matter

With either 10,922 or 10,923 rows, R uses 14 bits. We can divide
the 32,768 possible 15-bit inputs into two sets of 16,384.
Using R's method we get one input per row in each set.

At 10,922 rows we can give each row a third input since
$3(10,922)=32,766$. At 10,923 we cannot since
$3(10,923)=32,769$. So we used 15 bits at 10,922 and kept
R's method at 10,923.

In both experiments we treated 4,915 units. We timed the whole
upper-tail test of a treated sum using 10,000 assignments.
Each entry gives median elapsed milliseconds over three seeds.

| Computer | Units | Current | First prototype | Switch |
|---|---:|---:|---:|---:|
| Laptop | 10,922 | 494 | 397 | 345 |
| Laptop | 10,923 | 498 | 521 | 498 |
| Koelsch | 10,922 | 1,357 | 1,256 | 1,181 |
| Koelsch | 10,923 | 1,352 | 1,561 | 1,379 |

## How often we saved time

For each of ten sizes we treated about 40% or 45% on two computers.
We [compared the switch with the current package](../dev/storage-and-draws/corrections/summary.csv)
at the nearest millisecond.

| How we chose a row for corrections | Faster | Same | Slower |
|---|---:|---:|---:|
| Used 15 bits | 18 | 1 | 1 |
| Kept R's method | 3 | 1 | 16 |

The exception among the 15-bit cases was on the laptop with 3,640
units and about 45% treated. We took 133 milliseconds instead of
125. Reducing rejections does not guarantee a faster test.

We also timed direct selection alone and one mixed design.
In the mixed design we took 84 instead of 86 milliseconds on
the laptop and 392 instead of 389 on Koelsch. I would repeat
those measurements before drawing conclusions.

Each machine verified 42 expectations for the sampler and 16
for the benchmark. We matched the ordered sums, tie counts and
final random states across computers for $22(3)(3)=198$ tests
per machine. Keeping R's method reproduced the current seeded
draws. Switching can change them.

## What to test next

We chose the method once per stratum per batch, but in the
[C++ source](../dev/storage-and-draws/corrections/policy.h) we
still check that choice at each proposal. We do not know how
much time that check takes after compilation. Should we try
choosing between two separate correction loops before making
the first proposal?

