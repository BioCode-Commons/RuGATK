#!/usr/bin/env bash
# Build the pinned BWA C implementation and image codec, without Java/JNI.
set -euo pipefail
export LC_ALL=C TZ=UTC SOURCE_DATE_EPOCH=1501878867
if [[ $# != 3 || $(uname -sm) != 'Linux x86_64' ]]; then
    echo "Usage on x86-64 GNU/Linux: $0 GATK_BWAMEM_GIT_DIRECTORY BWA_GIT_DIRECTORY OUTPUT_DIRECTORY" >&2
    exit 2
fi
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
binding_source=$(cd -- "$1" && pwd -P)
bwa_source=$(cd -- "$2" && pwd -P)
mkdir -p -- "$3"
dest=$(cd -- "$3" && pwd -P)
work=$(mktemp -d "${TMPDIR:-/tmp}/rugatk-bwa.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
binding_revision=b047bc288ad10560c113ff2a4b6e51642b431d46
bwa_revision=cb950614ce7217788780b9a8d445c64cd4d8f62e
name=librugatk_bwa.so
# Extract committed objects only. The JNI wrapper and all Java sources are excluded.
git --no-replace-objects -C "$binding_source" archive --format=tar "$binding_revision" \
    LICENSE src/main/c/jnibwa.c src/main/c/jnibwa.h > "$work/codec.tar"
git --no-replace-objects -C "$bwa_source" archive --format=tar "$bwa_revision" > "$work/bwa.tar"
(cd "$work"; sha256sum --strict -c "$here/source-archives.sha256")
tar -xf "$work/codec.tar" -C "$work"
mkdir -- "$work/src/main/c/bwa"
tar -xf "$work/bwa.tar" -C "$work/src/main/c/bwa"
unset AS CXXFLAGS CFLAGS LDFLAGS CPPFLAGS MAKEFLAGS GCC_EXEC_PREFIX COMPILER_PATH LIBRARY_PATH CPATH C_INCLUDE_PATH
cd "$work/src/main/c"
flags=(-O2 -std=gnu11 -fPIC -fcommon -Wall -Wno-unused-function -include "$here/symbol_names.h")
# This old BWA release uses tentative common definitions; -fcommon retains its
# original C linkage behavior on current GCC without changing the sources.
objects=()
for stem in utils kthread kstring ksw bwt bntseq bwa bwamem bwamem_pair bwamem_extra malloc_wrap bwtindex rle rope is; do
    gcc "${flags[@]}" -DHAVE_PTHREAD -DUSE_MALLOC_WRAPPERS -c "bwa/$stem.c" -o "$stem.o"
    objects+=("$stem.o")
done
ar rcsD libbwa.a "${objects[@]}"
gcc "${flags[@]}" -c jnibwa.c -o image_codec.o
gcc "${flags[@]}" -Werror=incompatible-pointer-types -fsyntax-only -I. "$here/native_abi.c"
symbols=(rugatk_bwa_align rugatk_bwa_contig_names rugatk_bwa_image_close rugatk_bwa_image_create rugatk_bwa_image_open rugatk_bwa_index_build rugatk_bwa_options_init)
{
    echo '{ global:'
    printf '  %s;\n' "${symbols[@]}"
    echo 'local: *; };'
} > exports.map
require=()
for symbol in "${symbols[@]}"; do require+=("-Wl,--require-defined=$symbol"); done
gcc -shared -Wl,-z,now,-z,defs,-z,relro,-z,noexecstack,--strip-debug \
    -Wl,--version-script=exports.map,-soname,"$name" "${require[@]}" \
    image_codec.o libbwa.a -lm -lz -lpthread -o "$name"
printf '%s\n' "${symbols[@]}" | sort > required
nm -D --defined-only --format=posix "$name" | awk '{print $1}' | sort > provided
diff -u required provided
if readelf --dyn-syms --wide "$name" | grep -Eq 'Java_|JNI_|JVM_|JNIEnv'; then
    echo 'Unexpected Java/JNI symbol; nothing installed.' >&2; exit 1
fi
if readelf -d "$name" | grep -Ei 'NEEDED.*(jvm|java|jli)'; then
    echo 'Unexpected JVM dependency; nothing installed.' >&2; exit 1
fi
expected=$(awk -F'"' '/const BWA_SHA256:/ {print $2}' "$here/release.rs")
expected_bytes=$(awk '/const BWA_BYTES:/ {gsub(/;/,"",$6);print $6}' "$here/release.rs")
if [[ ! $expected =~ ^[0-9a-f]{64}$ ]] || [[ $(stat -c%s "$name") != "$expected_bytes" ]] || ! echo "$expected  $name" | sha256sum --strict -c -; then
    echo 'BWA library differs from the release toolchain pin; nothing installed.' >&2
    sha256sum "$name" >&2
    stat -c '%s bytes' "$name" >&2
    exit 1
fi
install -D -m644 "$work/LICENSE" "$dest/licenses/BWA/native-codec-LICENSE"
install -D -m644 bwa/LICENSE.txt "$dest/licenses/BWA/LICENSE.txt"
install -m644 "$name" "$dest/$name"
sha256sum "$dest/$name"
