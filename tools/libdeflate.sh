#!/bin/sh
# Builds libdeflate as a static library into $1 (default /usr/local), so that a wheel needs no copy of it on the user's machine.
set -eu
to=${1:-/usr/local}
v=1.24
sum=a0dda1c4b804742066db07b9510876edd09cc0ca06cdc32c5dfe1b2016a26463
dir=$(mktemp -d)
cd "$dir"
curl -sSfL --retry 4 -o l.tgz "https://github.com/ebiggers/libdeflate/releases/download/v$v/libdeflate-$v.tar.gz"
if command -v sha256sum > /dev/null; then echo "$sum  l.tgz" | sha256sum -c -; else echo "$sum  l.tgz" | shasum -a 256 -c -; fi
tar xzf l.tgz
cmake -S "libdeflate-$v" -B b -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$to" -DCMAKE_INSTALL_LIBDIR=lib -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DLIBDEFLATE_BUILD_SHARED_LIB=OFF -DLIBDEFLATE_BUILD_GZIP=OFF
cmake --build b -j 4
cmake --install b
rm -rf "$dir"
