# Reproducing the CMRSS profiles on Koelsch

We used the same versions, R libraries and thread settings as the
[public sampler benchmark](README.md). We ran the commands below
from the fastRI root. Here `saved` is the directory from that benchmark
with the three original direct results. The variable `cmrss` names the
frozen CMRSS 0.2.25 source directory.

We first used the installed CMRSS without line numbers. R 4.6.2
adjusted the requested interval of 0.005 seconds to 0.010 seconds.
We then installed the frozen copy with line numbers in a temporary
library. We used the second set of profiles for all reported times.
Both sets used the original worker without edits.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
saved=public-runs-Y4y6t7nV
cmrss=../../joint-LIzNOhzs/CMRSS_jake
work=$(mktemp -d "$PWD/profile-XXXXXXXX")
mkdir "$work/lib" "$work/lines"
cp -R "$cmrss" "$work/CMRSS"
R CMD INSTALL --with-keep.source --library="$work/lib" "$work/CMRSS"
export R_LIBS="$work/lib:$R_LIBS"
for seed in 601 602 603; do
  Rscript --vanilla -e "Rprof(\"$work/lines/$seed.prof\", interval = 0.010, line.profiling = TRUE, event = \"cpu\"); source(\"dev/cmrss-benchmark/public-worker.R\"); Rprof(NULL)" direct "$seed" "$work/lines"
  cmp "$work/lines/$seed-direct.rds" "$saved/$seed-direct.rds"
done
```

## Reading the samples

Each line of the profile after the header and file declarations
records a sample. We counted rows containing the indicated calls.
A row can contain several calls because one function calls another.
For example, `public_analysis` includes both the test and the limits.
Restricting the total to that function excludes startup and saving.

The first command identifies the file number of `CMRSS_CRE.R`,
which varied across seeds. The next eight commands give the sample
counts in column order in `profile-koelsch.csv`, starting at
`analysis`. In these profiles R recorded the CMRSS line number
immediately before `com_conf_quant_larger_trt`.

```sh
cd "$work"
grep -H '^#File .*CMRSS_CRE.R' lines/*.prof
grep -c '"public_analysis"' lines/*.prof
grep -c '"com_conf_quant_larger_cre".*"public_analysis"' lines/*.prof
grep -c '"f" [0-9]*#741 "com_conf_quant_larger_trt"' lines/*.prof
grep -c '"f" "uniroot" [0-9]*#742 "com_conf_quant_larger_trt"' lines/*.prof
grep -c '"f" .*\.External2.*"uniroot" [0-9]*#742 "com_conf_quant_larger_trt"' lines/*.prof
grep -c '"whole_share_at_least".*"com_conf_quant_larger_trt"' lines/*.prof
grep -c '"treated_ranks_under_hypothesis".*"com_conf_quant_larger_trt"' lines/*.prof
grep -c '"public_null".*"public_analysis"' lines/*.prof
```

At line 742 CMRSS calls `uniroot()` only after confirming the
endpoint conditions for a downward crossing. In this case R
uses the supplied interval. Its direct calls to `f` evaluate the
two ends and the returned root. During the search R calls `f`
through `.External2`. The sample counts for those two paths are
separate. R's printed `stats::uniroot` shows the calls in this
version of R.

## After reusing the endpoint values

We ran a separate profile for seed 602 after the six timed analyses.
We used the environment in the [endpoint instructions](README.md)
and started in the fastRI root. The four counts were 2,494 for the
analysis, 1,202 for the tail comparisons, 968 for the ranks and 29
for preparing the null distributions. Each sample represents 0.01
CPU seconds. The output file agreed with the earlier result.

```sh
d=$(mktemp -d "$PWD/profile-XXXXXXXX")
Rscript --vanilla -e "Rprof(\"$d/602.prof\", interval=0.01, event=\"cpu\"); source(\"dev/cmrss-benchmark/public-worker.R\"); Rprof(NULL)" direct 602 "$d" reuse
cmp "$d/602-reuse.rds" "$saved/602-direct.rds"
grep -c "public_analysis" "$d/602.prof"
grep -c "whole_share_at_least.*com_conf_quant_larger_trt" "$d/602.prof"
grep -c "treated_ranks_under_hypothesis.*com_conf_quant_larger_trt" "$d/602.prof"
grep -c "public_null.*public_analysis" "$d/602.prof"
```
