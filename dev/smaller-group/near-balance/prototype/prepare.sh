# From the fastRI root, prepare a fresh work directory for this comparison.
set -eu
dest=$1
group=dev/smaller-group
here=$group/near-balance/prototype
shasum -a 256 -c "$group/public/source.sha256"
cp fastRI_0.0.0.9005.tar.gz "$here/build.sh" "$here/unequal.patch" \
   "$here/time.sh" "$group/near-balance/test-unequal.R" "$dest/"
# Use the private library only for the prototype. Both builds expose
# cpp_smaller. The shared worker checks the library path at startup.
sed 's/if method == "smaller" else/if method == "prototype" else/' \
    "$group/timing/run.py" > "$dest/run.py"
sed -e 's/^sampler <- if (npairs > 0).*/sampler <- if (method == "prototype") { "cpp_smaller" } else { method }/' \
    -e 's/counts <- 9L \* n \/ 10L/counts <- as.integer(Sys.getenv("TREATED"))/' \
    "$group/timing/worker.R" > "$dest/worker.R"
# Use the slot previously occupied by cpp so that the order stays balanced.
sed -e 's/(1000, 5000, 9000)/(4900, 5000, 5100)/' \
    -e 's/"cpp",/"prototype",/' \
    -e 's/treated \/\/ 1000/{4900: 1, 5000: 5, 5100: 9}[treated]/' \
    "$group/fractions/fractions.py" > "$dest/fractions.py"
sed -e 's/first 1,000 selected/first 4,900 selected/' \
    -e 's/read_draws(1000,/read_draws(4900,/' \
    -e 's/read_draws(9000,/read_draws(5100,/' \
    "$group/fractions/verify.R" > "$dest/verify.R"
