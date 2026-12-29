#!/usr/bin/env bash
# Build just the two upstream DEFLATE implementations, without the JVM wrappers.
set -euo pipefail
export LC_ALL=C
if [[ $# != 2 || $(uname -sm) != "Linux x86_64" ]]; then
    echo "Usage on x86-64 GNU/Linux: $0 GKL_GIT_DIRECTORY OUTPUT_DIRECTORY" >&2
    exit 2
fi
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
source_dir=$(cd -- "$1" && pwd -P)
mkdir -p -- "$2"
dest=$(cd -- "$2" && pwd -P)
version=e4b33e5be1d092c5f3151cab6144929cdbd70aaa
root=src/main/native/compression
name=librugatk_deflate.so
jobs=${NUM_JOBS:-4}
[[ $jobs =~ ^[1-9][0-9]*$ ]] || { echo "Invalid NUM_JOBS" >&2; exit 2; }
work=$(mktemp -d /tmp/rugatk-deflate.XXXXXXXX)
trap 'rm -rf -- "$work"' EXIT

# Read committed objects, never generated files from a previous build.
git --no-replace-objects -C "$source_dir" archive "$version" LICENSE \
    "$root/isa-l-master" "$root/otc_zlib" "$root/otc_zlib.patch" | tar -xf - -C "$work"
cd "$work/$root"
unset AS CXXFLAGS CFLAGS LDFLAGS CPPFLAGS MAKEFLAGS
export CC=gcc
(
    cd otc_zlib
    patch --batch --fuzz=0 configure < ../otc_zlib.patch
    CFLAGS="-O3 -std=gnu11" ./configure --static
    make -j"$jobs" libz.a
)
(
    cd isa-l-master
    ./autogen.sh
    CFLAGS="-O2 -std=gnu11" ./configure --with-pic=yes --enable-static
    make -j"$jobs" libisal.la
)
gcc -std=gnu11 -fsyntax-only -Iisa-l-master/include -Iotc_zlib "$here/codec_abi.c"

symbols=(isal_deflate_stateless_init isal_deflate_stateless deflateInit2_ deflate deflateEnd zlibVersion)
flags=()
for fn in "${symbols[@]}"; do flags+=("-Wl,--require-defined=$fn"); done
{
    echo '{ global:'
    printf '  %s;\n' "${symbols[@]}"
    echo 'local: *; };'
} > exports.map
gcc -shared -Wl,-z,now,-z,defs,-z,relro,-z,noexecstack,--strip-debug \
    -Wl,--version-script=exports.map,-soname,"$name" "${flags[@]}" \
    otc_zlib/libz.a isa-l-master/.libs/libisal.a -o "$name"
printf '%s\n' "${symbols[@]}" | sort > required
nm -D --defined-only --format=posix "$name" | awk '{print $1}' | sort > provided
diff -u required provided
# Check the same pin as Cargo and the runtime before replacing any files.
expected=$(awk -F'"' '/const GKL_SHA:/ { print $2 }' "$here/release.rs")
if [[ ! $expected =~ ^[0-9a-f]{64}$ ]] || ! echo "$expected  $name" | sha256sum --strict -c -; then
    echo "Codec does not match the release toolchain. Nothing installed." >&2
    exit 1
fi
install -D -m644 "$work/LICENSE" "$dest/licenses/GKL/LICENSE"
for lib in isa-l-master otc_zlib; do
    install -D -m644 "$lib/LICENSE" "$dest/licenses/GKL/$lib/LICENSE"
done
install -m644 "$name" "$dest/$name"
sha256sum "$dest/$name"
