# Reducing the spacing of whole-number scores

We used a temporary C++ helper before fastRI's private
`.exact_linear_tail()` at ca7752a. We kept the 2 MiB array limit.
For numerical and statistical checks we used enumeration and R's
Wilcoxon probabilities. The helper has no package entry point.

From fastRI we ran the following commands in Bash or zsh.
We used R 4.6.2, testthat and a C++ compiler with C++17 or
later. On Koelsch we used mambaR461 with PKG_CXXFLAGS=-O2
and supplied koelsch as the machine name.

```sh
set -eo pipefail
t=$(mktemp -d)
git archive --prefix=fastRI/ ca7752a DESCRIPTION NAMESPACE LICENSE R man src |
  tar -xf - -C "$t"
cp dev/exact-spacing/{*.R,spacing.cpp} "$t/"
cd "$t"
mkdir lib
export R_LIBS="$PWD/lib" TESTTHAT_EDITION=3
R CMD INSTALL -l lib fastRI
R CMD SHLIB spacing.cpp
Rscript --vanilla test-spacing.R
Rscript --vanilla time.R laptop
```

We saved spacing.csv under each computer's name. To reproduce
summary.csv we ran `Rscript --vanilla report.R` in this directory.

We timed six repetitions per setting, alternating the order of
the two methods. At each repetition we averaged three calls for
the ranks 21 through 52 and 50 calls for ranks 32 and 34 through
64. We report median seconds per call. The reduced method
includes validating the scores twice. We report bytes allocated
to the two probability arrays only. A zero in that column means
we used the map. We did not measure total process memory here.
