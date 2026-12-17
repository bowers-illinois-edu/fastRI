# From the fastRI root, recreate the pre-change sources in a fresh
# directory. The public checkout and the user's R library stay untouched.
set -eu
root=$PWD
study=$root/dev/smaller-group/range
shasum -a 256 -c "$study/public/source.sha256"
dest=$1
mkdir "$dest/fastRI" "$dest/experiment"
dest=$(cd "$dest" && pwd)
cp -RL R man DESCRIPTION NAMESPACE LICENSE "$dest/fastRI/"
mkdir "$dest/fastRI/src"
cp src/assignment_batch.cpp src/draw_output.h src/exact_rank_sums.cpp src/revdoor.h "$dest/fastRI/src/"
cd "$dest/fastRI"
patch -p1 < "$study/previous.patch"
group=$root/dev/smaller-group
shasum -a 256 -c "$group/public/source.sha256"
mkdir dev
ln -s "$group" dev/smaller-group
# Keep the link to the driver outside the package archive.
COPYFILE_DISABLE=1 tar --format=ustar -czf "$dest/experiment/fastRI_0.0.0.9005.tar.gz" \
    -C "$dest" fastRI/DESCRIPTION fastRI/LICENSE fastRI/NAMESPACE fastRI/man fastRI/R fastRI/src
mv "$dest/experiment/fastRI_0.0.0.9005.tar.gz" .
here=$group/near-balance/prototype
sh "$here/prepare.sh" "$dest/experiment"
cp "$here/replay.R" "$study/range.sh" "$dest/experiment/"
