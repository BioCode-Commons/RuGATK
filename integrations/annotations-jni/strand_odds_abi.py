"""Keep the release Math.log call sites and array diagnostics inside calculateSOR."""
from native_overlay import Reader, u2, u4


def calculate_sor(pool, content, owner, native_owner):
    r = Reader(content)
    r.take(4)
    code = bytearray(r.take(r.u4()))
    symmetric = ("strandOddsRatio", "(DDDD)D")
    within = ("strandOddsWithin", "(DD)D")

    def replace(start, stop, expected, arguments, method):
        if code[start:stop] != bytes.fromhex(expected):
            raise ValueError("Unexpected pinned StrandOddsRatio.calculateSOR")
        call = bytes.fromhex(arguments) + b"\xb8" + u2(pool.method(native_owner, *method))
        code[start:stop] = call.ljust(stop - start, b"\x00")

    # The original local variables, stores, exception points and line numbers stay valid.
    replace(38, 57, "27 29 6f 18 05 18 07 6f 6b 29 27 6f 18 07 18 05 6f 6b 63",
            "27 29 18 05 18 07", symmetric)
    replace(59, 70, "27 29 b8 00 44 27 29 b8 00 47 6f", "27 29", within)
    replace(72, 87, "18 07 18 05 b8 00 44 18 07 18 05 b8 00 47 6f", "18 07 18 05", within)
    body = u2(8) + content[2:4] + u4(len(code)) + code + content[r.pos:]
    return body, [symmetric, within]
