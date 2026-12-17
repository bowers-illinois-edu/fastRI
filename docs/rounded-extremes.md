# When R stores different treated sums as the same number

On December 16 we ran `devtools::check()` on fastRI 0.0.0.9006
with R 4.6.2 on the laptop. R reported zero errors, warnings or
notes. All 1,032 expectations succeeded without skips.

In one stratum we treat one of three units with scores -1, 0, 1.
In a second stratum we always treat one unit with score $2^{60}$.
Adding that fixed score cannot change the order of the three sums.
Only one assignment attains the maximum, so the upper-tail p-value
at the maximum is 1/3. R stores all three sums as the same number.
Before the fix fastRI returned 1.

```r
devtools::load_all()
y <- c(-1, 0, 1, 2^60)
z <- c(0, 0, 1, 1)
block <- c(1, 1, 1, 2)
length(unique(2^60 + (-1:1)))  # 1
fastperm_spa_linear(y, z, block, "greater")$p.value  # 0.3333333
```

For a one-sided test, `fastperm_spa_linear()` now compares treated
and control scores within each stratum. We attain the maximum
when no control score exceeds any treated score in its stratum.
The reverse comparison identifies the minimum. When both conditions
hold, the sum is constant. Both inclusive tails then equal one.

In `saddlepoint_tail()` the caller supplies a threshold. When
distinct extremes both round to that threshold, fastRI reports
a precision error. We get the same error if an observed interior
sum rounds to an extreme. In this example we can omit the fixed
stratum to distinguish the three sums.

Two agents reviewed the [11 additional expectations](../tests/testthat/test-rounded-extremes.R).
Six failed before the fix. All 11 now succeed.

The built package returned 1/3 for the upper tail at the maximum
and the lower tail at the minimum.
