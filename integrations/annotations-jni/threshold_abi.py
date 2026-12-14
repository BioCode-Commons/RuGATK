"""Keep the pinned JDK operations, their order and original caller locations."""
from native_overlay import Reader, attr, u2, u4

MUTABLE = "Lorg/apache/commons/lang3/mutable/MutableDouble;"
LIST = "Ljava/util/List;"


def body_with_lines(pool, content, owner, binding, bridge, expected_size, cut, prefix, load, stack, line):
    reader = Reader(content)
    reader.u2()
    locals_ = reader.u2()
    original = reader.take(reader.u4())
    if len(original) != expected_size or reader.u2():
        raise ValueError(f"Unexpected threshold method in {owner}")
    body = (original[:cut] if prefix is None else prefix) + load
    call_at = len(body)
    body += b"\xb8" + u2(pool.method(bridge, *binding)) + b"\xaf"
    lines = {}
    debug_tables = []
    for _ in range(reader.u2()):
        name = reader.u2()
        value = reader.take(reader.u4())
        if pool.utf8[name] == b"LineNumberTable":
            entries = Reader(value)
            for _ in range(entries.u2()):
                offset, source = entries.u2(), entries.u2()
                if offset < cut:
                    lines[offset] = source
        elif pool.utf8[name] in (b"LocalVariableTable", b"LocalVariableTypeTable"):
            entries = Reader(value)
            kept = []
            for _ in range(entries.u2()):
                start, length, declaration = entries.u2(), entries.u2(), entries.take(6)
                if start < cut:
                    end = min(start + length, len(body))
                    kept.append(u2(start) + u2(end - start) + declaration)
            debug_tables.append(attr(name, u2(len(kept)) + b"".join(kept)))
    lines[call_at] = line
    table = attr(pool.utf("LineNumberTable"), u2(len(lines)) + b"".join(u2(i) + u2(n) for i, n in lines.items()))
    tables = [table, *debug_tables]
    return u2(stack) + u2(locals_) + u4(len(body)) + body + u2(0) + u2(len(tables)) + b"".join(tables), [binding]


def optimal(pool, content, owner, bridge):
    # Keep validation, the original sort, stream (including its user-supplied
    # spliterator), MutableDouble constructors and the original List.size call.
    binding = ("thresholdOptimal", f"({LIST}D{MUTABLE}{MUTABLE}{MUTABLE}I)D")
    load = bytes.fromhex("2a 27 19 05 19 06 19 07 15 0b")
    return body_with_lines(pool, content, owner, binding, bridge, 258, 77, None, load, 8, 86)


def fdr(pool, content, owner, bridge):
    binding = ("thresholdFdr", f"({LIST}DI)D")
    return body_with_lines(pool, content, owner, binding, bridge, 114, 24, None,
                           bytes.fromhex("2a 27 15 07"), 4, 120)


def complement(pool, content, owner, bridge):
    original = Reader(content)
    original.take(4)
    body = original.take(original.u4())
    if len(body) != 7 or body[:3] != bytes.fromhex("0f 2a b6") or body[5:] != bytes.fromhex("67 af"):
        raise ValueError(f"Unexpected stream mapper in {owner}")
    # Keep Double.doubleValue in its original Java lambda frame for null handling.
    return body_with_lines(pool, content, owner, ("thresholdComplement", "(D)D"),
                           bridge, 7, 5, body[1:5], b"", 2, 74)


def learn(pool, content, owner, bridge):
    reader = Reader(content)
    reader.take(4)
    original = reader.take(reader.u4())
    if len(original) != 100 or original[10:12] != bytes.fromhex("2e aa") or original[95:97] != bytes.fromhex("2a b6"):
        raise ValueError(f"Unexpected threshold strategy switch in {owner}")
    # Keep the release enum switch-map access (including the original null check)
    # and virtual clear(), which a subclass can override.
    binding = ("thresholdLearn", f"(IL{owner};)V")
    body = original[:11] + b"\x2a\xb8" + u2(pool.method(bridge, *binding)) + original[95:]
    lines = attr(pool.utf("LineNumberTable"), u2(2) + u2(0) + u2(37) + u2(15) + u2(49))
    return u2(2) + u2(1) + u4(len(body)) + body + u2(0) + u2(1) + lines, [binding]
