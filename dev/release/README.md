# Testing the packages that call fastRI

Before we change a calculation, we record the results from the
current build. We repeat the same calls with the candidate. We
use separate R sessions and the same versions of the callers.
The installed packages in the default library can be older than
the source trees in ~/repos. We record the path, version and
source revision of each package.

## What to repeat for each change

1. Check which packages call the affected functions. Read their
   DESCRIPTION, NAMESPACE and R files. Search for imported names
   as well as calls with `fastRI::`. Include new callers when
   they start using fastRI.
2. Run the relevant tests in those packages before and after
   the change. Run [the comparison of public calls](test-linear-callers.R)
   for riposte and CMRSS. Use identical inputs, seeds and R settings.
   Check for skipped tests and warnings as well as errors.
3. For changes to a p-value, derive the expected answer independently.
   Enumerate small designs where possible. For an approximation,
   check its calculation separately from its agreement with enumeration.
   If correcting an error changes a result, keep an example with
   the old value, the new value and the independent calculation.
4. For changes to sampling, compare the assignment columns in order,
   the treatment counts in every stratum, results with supplied
   assignments and the final state of R's random number generator.
   A matching p-value alone can hide a different sequence.
5. Before release, repeat the full suites for the current callers on
   clean copies. Record package revisions, seeds, successes, failures,
   warnings and skips. Use the same seed and compare per-test results.
   In CMRSS 0.3.1.9001 we previously saw two warnings about tied
   outcomes and four skipped tests for a proposed p-value change.
   Repeat the public comparisons on the laptop and Koelsch.

## Which calls to exercise

- riposte uses `fastperm_spa_linear()` for each component of the
  unadjusted Cauchy test. Check both the individual and combined
  p-values. Also test the quadratic calculation and optional
  minimum-p draws. Run the six combinations
  separately while they remain in the riposte-draws checkout.
- CMRSS uses `complete_randomization_batches()` and
  `blocked_randomization_batches()`. Run its tests named
  `test-fastRI-*.R`, including checks of confidence limits.
  The older `test-cmrss-release.R` here was written for CMRSS 0.3.1.
- For changes to batch order, storage or draws, repeat the
  RItools simulation in the local dev/ritools-balance directory and compare
  the upper-tail decisions and p-values. This is a prototype.
  The RItools checkout at a27b6fe does not call fastRI.
- RIQITE at 9fb3074 supplies functions to CMRSS. It has no direct
  fastRI calls. Keep the [ri2 proposal](../../docs/ri2-proposal.md)
  separate until there is a caller to test.

## Comparing two builds

Use a fresh directory for each comparison. Set `callers` to the
library path containing fixed versions of riposte, CMRSS, RIQITE and
HiGHS. We used riposte 0.0.0.9018, CMRSS 0.3.1.9001 and RIQITE 1.0.2.
Set `before` and `after` to the two fastRI libraries. From the
fastRI project root run

```sh
set -e
work=$(mktemp -d)
testfile=dev/release/test-linear-callers.R
R_LIBS="$before:$callers" Rscript --vanilla "$testfile" record "$work/reference.rds" "$before"
R_LIBS="$after:$callers" Rscript --vanilla "$testfile" compare "$work/reference.rds" "$after"
```

The first run saves the reference. The second compares the
individual results and assignment matrices. Keep the reference
local. The script requires exact agreement for the examples here.
For any intended change explain and independently verify the difference.
Repeat separately on each platform so differences between
computers can be investigated independently.
