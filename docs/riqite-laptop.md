# RIQITE on the laptop

I recommend offering RIQITE a way to generate assignments in batches
while retaining its own scoring. I would make fastRI optional. At 10,000
draws RIQITE's own generator in batches saved most of the memory.

I used the same 1,000 units, 500 treated and Stephenson score with
parameter 10 as in docs/riqite-and-blocks.md. I timed the test of whether
the largest effect was at most zero and the calculation of all 1,000
lower confidence limits. RIQITE used the same null sums for both.

## Medians over three seeds

Each cell gives elapsed seconds and peak resident memory in MiB.
I ran the methods separately on a 36 GiB Mac. The batch size was 1,000.

| Draws | RIQITE | RIQITE in batches | fastRI draws with RIQITE scoring |
| ---: | ---: | ---: | ---: |
| 1,000 | 1.072 s / 201 | 1.076 s / 202 | 1.064 s / 206 |
| 10,000 | 1.316 s / 391 | 1.315 s / 236 | 1.240 s / 227 |

At 1,000 draws we used one batch in every case. The difference between
RIQITE and fastRI was 1.072 - 1.064 = 0.008 seconds.

At 10,000 draws, using fastRI saved 1.316 - 1.240 = 0.076 seconds.
Peak memory fell by (390.625 - 226.5625) / 390.625 = 42 percent.
With only three seeds and one study I would limit the comparison
to this example.

For every seed and draw count the methods agreed on the p-value.
The checksums also agreed for the ordered null sums, lower limits
and final random number state. At 10,000 draws all nine runs matched
the earlier Koelsch results on those measures.

The scripts and data are in dev/riqite-benchmark/. See laptop.csv
for all 18 runs and laptop-summary.csv for timing ranges. I used the
local RIQITE 1.0.2 in a temporary library. The installed version was 1.0.
