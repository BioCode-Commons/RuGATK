"""Keep the original JVM collection dispatch, unboxing and per-filter mutations."""
from native_overlay import attr, u2, u4


def straight(pool, body, stack, locals_count, scopes, line):
    length = len(body)
    variables = b"".join(u2(0) + u2(length) + u2(pool.utf(name)) + u2(pool.utf(descriptor)) + u2(slot)
                         for slot, name, descriptor in scopes)
    lines = attr(pool.utf("LineNumberTable"), u2(1) + u2(0) + u2(line))
    local_table = attr(pool.utf("LocalVariableTable"), u2(len(scopes)) + variables)
    return u2(stack) + u2(locals_count) + u4(length) + body + u2(0) + u2(2) + lines + local_table


def is_filtered(pool, content, owner, bridge):
    original = content[8:26]
    if int.from_bytes(content[4:8], "big") != 18 or original[:5] != bytes.fromhex("2c b6 00f8 26"):
        raise ValueError("Unexpected boxed probability in FilteringOutputStats")
    binding = ("filteringStatsIsFiltered", "(DD)Z")
    # The final four bytes box the boolean with the pinned Boolean.valueOf.
    body = original[:5] + b"\xb8" + u2(pool.method(bridge, *binding)) + original[14:]
    scopes = [(0, "threshold", "D"), (2, "p", "Ljava/lang/Double;")]
    return straight(pool, body, 4, 3, scopes, 36), [binding]


def record_call(pool, content, owner, bridge):
    if int.from_bytes(content[4:8], "big") != 66 or content[8:13] != bytes.fromhex("2d b6 00f8 27"):
        raise ValueError("Unexpected count update in FilteringOutputStats")
    binding = ("filteringStatsRecordCall", "(DDL" + owner + ";Ljava/lang/Class;)V")
    # p.doubleValue(), threshold, this, FilteringOutputStats.class.
    body = content[8:13] + b"\x2a\x13" + u2(pool.clazz(owner)) + b"\xb8" + u2(pool.method(bridge, *binding)) + b"\xb1"
    scopes = [(0, "this", "L" + owner + ";"), (1, "threshold", "D"), (3, "p", "Ljava/lang/Double;")]
    return straight(pool, body, 6, 4, scopes, 39), [binding]


def attribute_false_negative(pool, content, owner, bridge):
    original = bytearray(content)
    if original[32:52] != bytes.fromhex("18 07 14 0117 97 9e 0037 18 07 28 14 0117 67 97 9e 002c"):
        raise ValueError("Unexpected epsilon predicate in FilteringOutputStats")
    binding = ("filteringStatsAttributesFalseNegative", "(DD)Z")
    call = bytes.fromhex("18 07 28 b8") + u2(pool.method(bridge, *binding))
    # Keep both original stack map targets and the subsequent short-circuited List.get.
    original[32:52] = call + bytes(17 - len(call)) + bytes.fromhex("99 002c")
    return bytes(original), [binding]


def targets():
    return {
        ("lambda$recordCall$0", "(DLjava/lang/Double;)Ljava/lang/Boolean;"): is_filtered,
        ("lambda$recordCall$1", "(DLjava/lang/Double;)V"): record_call,
        ("lambda$recordCall$2", "(IDLjava/util/List;Ljava/util/List;Ljava/util/Map$Entry;)V"): attribute_false_negative,
    }
