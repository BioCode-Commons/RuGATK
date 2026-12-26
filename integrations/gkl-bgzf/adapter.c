// Load the original native encoders privately, without a Java runtime.
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdlib.h>
#include <stdint.h>
#include <zlib.h>
#include "igzip_lib.h"

struct libdeflate_compressor;
struct encoder {
    void *library;
    __typeof__(&isal_deflate_stateless_init) init;
    __typeof__(&isal_deflate_stateless) compress_stateless;
    __typeof__(&deflateInit2_) start;
    __typeof__(&deflate) compress_stream;
    __typeof__(&deflateEnd) finish;
    __typeof__(&zlibVersion) version;
    struct isal_zstream stream;
    struct isal_zstream *spares;
    uint8_t *buffer;
    struct libdeflate_compressor *(*allocate)(int);
    void (*release)(struct libdeflate_compressor *);
    size_t (*deflate_raw)(struct libdeflate_compressor *, const void *, size_t, void *, size_t);
    struct libdeflate_compressor *raw;
    int level;
};
void rugatk_bgzf_free(struct encoder *ctx) {
    if (ctx->raw) ctx->release(ctx->raw);
    if (ctx->library) dlclose(ctx->library);
    free(ctx->spares);
    free(ctx->buffer);
    free(ctx);
}
struct encoder *rugatk_bgzf_init(const char *path, int htsjdk) {
    struct encoder *ctx = calloc(1, sizeof(*ctx));
    if (!ctx) return NULL;
    ctx->library = dlopen(path, RTLD_NOW | RTLD_LOCAL | RTLD_DEEPBIND);
    if (!ctx->library) goto fail;
#define LOAD(field,sym) do { ctx->field = dlsym(ctx->library, #sym); if (!ctx->field) goto fail; } while(0)
    if (htsjdk) {
        LOAD(allocate, libdeflate_alloc_compressor);
        LOAD(release, libdeflate_free_compressor);
        LOAD(deflate_raw, libdeflate_deflate_compress);
        return ctx;
    }
    LOAD(init,isal_deflate_stateless_init);
    LOAD(compress_stateless,isal_deflate_stateless);
    LOAD(start,deflateInit2_);
    LOAD(compress_stream,deflate);
    LOAD(finish,deflateEnd);
    LOAD(version,zlibVersion);
    ctx->buffer = calloc(1, ISAL_DEF_LVL2_DEFAULT > ISAL_DEF_LVL1_DEFAULT ? ISAL_DEF_LVL2_DEFAULT : ISAL_DEF_LVL1_DEFAULT);
    if (ctx->buffer) return ctx;
fail:
    rugatk_bgzf_free(ctx);
    return NULL;
}
int rugatk_htsjdk(struct encoder *ctx, int level, const uint8_t *src, uint32_t size, uint8_t *dest, uint32_t capacity) {
    if (!ctx->allocate) return -1;
    if (!ctx->raw || ctx->level != level) {
        if (ctx->raw) ctx->release(ctx->raw);
        ctx->raw = ctx->allocate(level);
        if (!ctx->raw) return -1;
        ctx->level = level;
    }
    size_t n = ctx->deflate_raw(ctx->raw, src, size, dest, capacity);
    return n > capacity ? -1 : (int)n;
}
// Keep the ABI and allocation of ISA-L's private structs in this translation unit.
void *rugatk_isal_spare(void *owner, uint32_t index) {
    struct encoder *ctx = owner;
    if (index >= 4) return NULL;
    if (!ctx->spares) ctx->spares = calloc(4, sizeof(*ctx->spares));
    return ctx->spares ? &ctx->spares[index] : NULL;
}
extern void *rugatk_select_isal(void *, void *, uint32_t, const uint8_t *, uint32_t);
int rugatk_isal(struct encoder *ctx, int level, const uint8_t *src, uint32_t size, uint8_t *dest, uint32_t capacity) {
    uint32_t slots = level == 1 ? IGZIP_LVL1_HASH_SIZE : IGZIP_LVL2_HASH_SIZE;
    struct isal_zstream *z = rugatk_select_isal(ctx, &ctx->stream, slots, src, size);
    ctx->init(z);
    z->level = level;
    z->level_buf = ctx->buffer;
    z->level_buf_size = level == 1 ? ISAL_DEF_LVL1_DEFAULT : ISAL_DEF_LVL2_DEFAULT;
    z->next_in = (uint8_t *)src;
    z->avail_in = size;
    z->end_of_stream = 1;
    z->next_out = dest;
    z->avail_out = capacity;
    int rc = ctx->compress_stateless(z);
    if (rc == STATELESS_OVERFLOW) return 0;
    if (rc != COMP_OK || z->avail_in || z->total_out > capacity) return -1;
    return (int)z->total_out;
}
int rugatk_deflate(struct encoder *ctx, int level, const uint8_t *src, uint32_t size, uint8_t *dest, uint32_t capacity) {
    z_stream z = {0};
    if (ctx->start(&z, level, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY, ctx->version(), sizeof z) != Z_OK) return -1;
    z.next_in = (uint8_t *)src;
    z.avail_in = size;
    z.next_out = dest;
    z.avail_out = capacity;
    int rc = ctx->compress_stream(&z, Z_FINISH);
    ctx->finish(&z);
    if (rc == Z_OK && z.avail_out == 0) return 0;
    if (rc != Z_STREAM_END || z.avail_in || z.total_out > capacity) return -1;
    return (int)z.total_out;
}
