"""Preserve original call frames for Mutect2 median mapping quality."""
from allele_data_abi import original_code
from base_quality_abi import frame, object_type, static
from coverage_abi import body


def aggregate(pool, original, owner, native):
    src, variables = original_code(original, pool)
    if len(src) != 22 or src[6:14].hex() != "990008103ca7000a":
        raise ValueError("Unexpected MappingQuality.aggregate")
    method = ("mappingQualityAggregate", "(Z)I")
    # Negative selects the Guava + MathUtils continuation. Its result may
    # itself be negative and is returned verbatim, after the selection.
    code = src[:6] + static(pool, native, method) + bytes.fromhex("599b0004ac57") + src[14:]
    args = [object_type(pool, owner), object_type(pool, "java/util/List")]
    return body(pool, code, [(0, 28)], [frame(14, -1, args, [b"\x01"])],
                variables, 2, 2), [method]


def include_ref(value):
    def install(pool, original, owner, native):
        src, variables = original_code(original, pool)
        if src != b"\x04\xac" or value not in (0, 1):
            raise ValueError("Unexpected MappingQuality.includeRefAllele")
        return body(pool, bytes((3 + value, 0xac)), [(0, 32)], [], variables, 1, 1), []
    return install


def read_value(actions):
    def install(pool, original, owner, native):
        src, variables = original_code(original, pool)
        if len(src) != 15 or src[5:7] != b"\x2b\xb9" or src[11] != 0xb8:
            raise ValueError("Unexpected MappingQuality.getValueForRead")
        calls = {"RequireRead": src[:5], "GetMappingQuality": src[5:11], "OptionalIntOf": src[11:14]}
        code = b"".join(calls[action] for action in actions) + b"\xb0"
        return body(pool, code, [(0, 39), (5, 40)], [], variables, 1, 3), []
    return install


def median(pool, original, owner, native):
    src, variables = original_code(original, pool)
    if len(src) != 39 or src[12:14] != b"\x2a\xb8" or src[31] != 0xb6:
        raise ValueError("Unexpected MathUtils.median(int[])")
    method = ("medianValues", "([I)[D")
    code = src[:13] + static(pool, native, method) + src[31:]
    return body(pool, code, [(0, 161), (5, 162)], [], variables, 3, 1), [method]
