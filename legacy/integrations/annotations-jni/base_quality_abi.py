"""Keep HTSJDK and caller-defined methods in their original Java call frames."""
from native_overlay import Reader, attr, u2, u4
from allele_data_abi import original_code
from coverage_abi import body

READ = "org/broadinstitute/hellbender/utils/read/GATKRead"
PAIR = "org/apache/commons/lang3/tuple/Pair"


def static(pool, owner, method):
    return b"\xb8" + u2(pool.method(owner, *method))


def object_type(pool, owner):
    return b"\x07" + u2(pool.clazz(owner))


def frame(offset, previous, locals_, stack=()):
    return (b"\xff" + u2(offset - previous - 1) + u2(len(locals_)) + b"".join(locals_)
            + u2(len(stack)) + b"".join(stack))


def keys(pool, original, owner, native):
    src, variables = original_code(original, pool)
    if len(src) != 6 or src[0] != 0x12 or src[2] != 0xb8:
        raise ValueError("Unexpected BaseQualityRankSumTest.getKeyNames")
    method = ("baseQualityKeys", "(Ljava/lang/Object;)Ljava/util/List;")
    code = src[:2] + static(pool, native, method) + b"\xb0"
    return body(pool, code, [(0, 33)], [], variables, 1, 1), [method]


def value(pool, original, owner, native):
    src, variables = original_code(original, pool)
    if len(src) != 42 or src[28:32] != bytes.fromhex("b6004a87"):
        raise ValueError("Unexpected BaseQualityRankSumTest.getReadBaseQuality")
    # Keep nonNull, vc.getStart, ReadUtils, and Optional.get at their source
    # lines. An int outside the signed Java byte range carries absence to Rust.
    method = ("baseQualityValue", "(I)D")
    code = (src[:18] + bytes.fromhex("990010") + src[21:31] +
            bytes.fromhex("a7000611ff7f") + static(pool, native, method) +
            bytes.fromhex("5c5c979a0007") + src[32:35] + b"\xb0\x58" + src[38:42])
    locals_ = [object_type(pool, READ), object_type(pool, "htsjdk/variant/variantcontext/VariantContext"),
               object_type(pool, "java/util/Optional")]
    frames = [frame(34, -1, locals_), frame(37, 34, locals_, [b"\x01"]),
              frame(50, 37, locals_, [b"\x03"])]
    return body(pool, code, [(0, 41), (5, 42), (14, 43)], frames, variables, 6, 3, {2: 14}), [method]


def quality_at(pool, original, owner, native):
    src, variables = original_code(original, pool)
    if len(src) != 90 or src[7:10] != bytes.fromhex("a1000d") or src[17] != 0xa2:
        raise ValueError("Unexpected ReadUtils.getReadBaseQualityAtReferenceCoordinate")
    before = ("coordinateBefore", "(II)Z")
    compare = static(pool, native, before)
    # GetEnd is evaluated only if the first comparison is false. Preserve the
    # original calls into GATKRead, the Commons Pair and HTSJDK CigarOperator.
    code = (src[:7] + compare + bytes.fromhex("9a0010") + src[10:17] +
            compare + bytes.fromhex("990007") + src[20:])
    args = [object_type(pool, READ), b"\x01"]
    with_pair = args + [object_type(pool, PAIR)]
    frames = [frame(26, -1, args), frame(30, 26, args),
              frame(92, 30, with_pair), frame(95, 92, with_pair, [object_type(pool, "java/util/Optional")])]
    lines = [(0, 730), (26, 731), (30, 733), (47, 734), (67, 735), (95, 734)]
    return body(pool, code, lines, frames, variables, 3, 3, {2: 47}), [before]


def index(pool, original, owner, native):
    r = Reader(original)
    old_stack = r.u2()
    locals_count = r.u2()
    src = bytearray(r.take(r.u4()))
    if len(src) != 182 or src[123:135].hex() != "15041ca300281c1506a20022" or r.u2() != 0:
        raise ValueError("Unexpected ReadUtils.getReadIndexForReferenceCoordinate")
    locate = ("readIndexAtCoordinate", "(IIII)J")
    # A sign-extended int denotes a hit. All Java int offsets remain valid,
    # and a miss has a wider tag. Keep the HTSJDK consumesReadBases callback
    # in the hit branch at the same source line, including deletions/skips.
    span = (bytes.fromhex("1d150415061c") + static(pool, native, locate) +
            bytes.fromhex("370b160b160b8885949a001f1909") + src[138:141] +
            bytes.fromhex("990009160b88a700041d360a"))
    if len(span) != 38:
        raise ValueError("Unexpected CIGAR index adapter size")
    src[123:155] = span
    src[43:45] = u2(175 - 42)
    src[173:175] = (35 - 172).to_bytes(2, "big", signed=True)
    i = b"\x01"
    initial = [i, object_type(pool, "htsjdk/samtools/Cigar"), i]
    loop = initial + [i, i, i, i, object_type(pool, "java/util/Iterator")]
    element = loop + [object_type(pool, "htsjdk/samtools/CigarElement"),
                      object_type(pool, "htsjdk/samtools/CigarOperator")]
    hit_locals = element + [b"\x00", b"\x04"]
    states = [(18, initial, []), (35, loop, []), (89, element, [i]), (90, element, [i, i]),
              (111, element, [i]), (119, element, [i]), (120, element, [i, i]),
              (158, hit_locals, []), (159, hit_locals, [i]),
              (172, loop, []), (175, loop[:-1], [])]
    maps = [frame(pc, states[k-1][0] if k else -1, slots, stack)
            for k, (pc, slots, stack) in enumerate(states)]
    nested = []
    for _ in range(r.u2()):
        name = r.u2()
        data = r.take(r.u4())
        if pool.utf8[name] == b"StackMapTable":
            data = u2(len(maps)) + b"".join(maps)
        elif pool.utf8[name] == b"LineNumberTable":
            rows = Reader(data)
            result = []
            for _ in range(rows.u2()):
                pc, line = rows.u2(), rows.u2()
                result.append(u2(144 if pc == 135 else (pc + 6 if pc >= 155 else pc)) + u2(line))
            data = u2(len(result)) + b"".join(result)
        elif pool.utf8[name] in (b"LocalVariableTable", b"LocalVariableTypeTable"):
            rows = Reader(data)
            result = []
            for _ in range(rows.u2()):
                start, length = rows.u2(), rows.u2()
                end = start + length
                start += 6 if start >= 155 else 0
                end += 6 if end >= 155 else 0
                result.append(u2(start) + u2(end - start) + rows.take(6))
            data = u2(len(result)) + b"".join(result)
        nested.append(attr(name, data))
    # The CIGAR adapter carries the tagged native result in long local 11.
    value = (u2(max(4, old_stack)) + u2(max(13, locals_count)) + u4(len(src)) + src +
             u2(0) + u2(len(nested)) + b"".join(nested))
    return value, [locate]
