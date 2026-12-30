/* Compile-time checks for the exact C layout consumed by the Rust bridge. */
#include <stddef.h>
#include <stdint.h>
#include "jnibwa.h"
_Static_assert(sizeof(void *) == 8, "BWA image ABI needs 64-bit pointers");
_Static_assert(sizeof(int) == 4 && sizeof(size_t) == 8, "BWA integer ABI");
_Static_assert(sizeof(mem_opt_t) == 168, "BWA options layout");
_Static_assert(offsetof(mem_opt_t, flag) == 60, "BWA flag offset");
_Static_assert(offsetof(mem_opt_t, min_seed_len) == 64, "BWA seed offset");
_Static_assert(offsetof(mem_opt_t, split_factor) == 76, "BWA split offset");
_Static_assert(offsetof(mem_opt_t, n_threads) == 92, "BWA threads offset");
_Static_assert(offsetof(mem_opt_t, drop_ratio) == 104, "BWA drop offset");
static int (*const build_signature)(const char *, const char *, int, int) = &bwa_idx_build;
static mem_opt_t *(*const options_signature)(void) = &mem_opt_init;
static int (*const create_signature)(const char *, const char *) = &jnibwa_createIndexFile;
static bwaidx_t *(*const open_signature)(int) = &jnibwa_openIndex;
static int (*const close_signature)(bwaidx_t *) = &jnibwa_destroyIndex;
static void *(*const names_signature)(bwaidx_t *, size_t *) = &jnibwa_getRefContigNames;
static void *(*const align_signature)(bwaidx_t *, mem_opt_t *, char *, size_t *) = &jnibwa_createAlignments;
