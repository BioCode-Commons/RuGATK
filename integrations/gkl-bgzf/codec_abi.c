/* Compile with the same headers and definitions as the two native codecs.
 * adapter.rs calls these C functions via dlsym and allocates both streams. */
#include <limits.h>
#include <stddef.h>
#include <igzip_lib.h>
#include <zlib.h>

#ifdef Z_PREFIX_SET
#error "The Rust loader resolves unprefixed zlib symbols"
#endif

#define ABI(expr) _Static_assert((expr), #expr)
#define FIELD(type, field, offset, bytes) \
    ABI(offsetof(type, field) == (offset) && sizeof(((type *)0)->field) == (bytes))
#define SIGNATURE(symbol, type) \
    _Static_assert(_Generic(&(symbol), type: 1, default: 0), #symbol " signature")

ABI(CHAR_BIT == 8 && sizeof(int) == 4 && sizeof(void *) == 8);

typedef struct isal_zstream Stream;
ABI(sizeof(Stream) == 82384 && _Alignof(Stream) == 8);
FIELD(Stream, next_in, 0, 8);
FIELD(Stream, avail_in, 8, 4);
FIELD(Stream, total_in, 12, 4);
FIELD(Stream, next_out, 16, 8);
FIELD(Stream, avail_out, 24, 4);
FIELD(Stream, total_out, 28, 4);
FIELD(Stream, hufftables, 32, 8);
FIELD(Stream, level, 40, 4);
FIELD(Stream, level_buf_size, 44, 4);
FIELD(Stream, level_buf, 48, 8);
FIELD(Stream, end_of_stream, 56, 2);
FIELD(Stream, flush, 58, 2);
FIELD(Stream, gzip_flag, 60, 2);
FIELD(Stream, hist_bits, 62, 2);
ABI(offsetof(Stream, internal_state) == 64);
ABI(ISAL_DEF_LVL1_DEFAULT == 282624 && ISAL_DEF_LVL2_DEFAULT == 331776);
ABI(IGZIP_LVL1_HASH_SIZE == 8192 && IGZIP_LVL2_HASH_SIZE == 32768);
ABI(NO_FLUSH == 0 && IGZIP_DEFLATE == 0);
ABI(COMP_OK == 0 && STATELESS_OVERFLOW == -1);
SIGNATURE(isal_deflate_stateless_init, void (*)(Stream *));
SIGNATURE(isal_deflate_stateless, int (*)(Stream *));

ABI(sizeof(z_stream) == 112 && _Alignof(z_stream) == 8);
FIELD(z_stream, next_in, 0, 8);
FIELD(z_stream, avail_in, 8, 4);
FIELD(z_stream, total_in, 16, 8);
FIELD(z_stream, next_out, 24, 8);
FIELD(z_stream, avail_out, 32, 4);
FIELD(z_stream, total_out, 40, 8);
ABI(MAX_WBITS >= 15 && MAX_MEM_LEVEL >= 8);
ABI(Z_DEFLATED == 8 && Z_DEFAULT_STRATEGY == 0 && Z_FINISH == 4);
ABI(Z_OK == 0 && Z_STREAM_END == 1);
SIGNATURE(deflateInit2_, int (*)(z_stream *, int, int, int, int, int, const char *, int));
SIGNATURE(deflate, int (*)(z_stream *, int));
SIGNATURE(deflateEnd, int (*)(z_stream *));
SIGNATURE(zlibVersion, const char *(*)(void));
