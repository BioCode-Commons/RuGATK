"""Keep the implicit JVM exceptions in the original frames and source lines."""
from functools import partial
from native_overlay import Reader, attr, u2, u4

DESC = "([BIB)D"


def adjustment(reverse, pool, content, owner, bridge):
    reader = Reader(content)
    reader.take(4)
    original = reader.take(reader.u4())
    size, access, guard_line, access_line = (46, 23, 34, 35) if reverse else (44, 21, 17, 18)
    if len(original) != size or original[access] != 0x33 or original[-2:] != b"\x6b\xaf":
        raise ValueError(f"Unexpected array scan in {owner}")
    method = ("bqdReverse" if reverse else "bqdForward", DESC)
    body = bytearray(b"\x2a\x1b\x1c\xb8" + u2(pool.method(bridge, *method)))
    body.extend(bytes.fromhex("5c 0e 98"))  # retain the score for the common return
    branch = len(body)
    body.extend(bytes.fromhex("9c 00 00 58"))
    lines = [(0, guard_line)]
    if reverse:
        body.extend(bytes.fromhex("2a be 57"))  # null reverse input fails at arraylength
    lines.append((len(body), access_line))
    body.extend(bytes.fromhex("2a 1b 04") + (b"\x60" if reverse else b"\x64") + b"\x33")
    # Only reached when Rust identified an invalid array access. That exact JVM baload
    # or arraylength raises before the conversion, with its normal helpful message.
    body.extend(bytes.fromhex("87 af"))
    ret = len(body)
    body[branch+1:branch+3] = u2(ret - branch)
    body.append(0xaf)
    line_table = u2(len(lines)) + b"".join(u2(pc) + u2(line) for pc, line in lines)
    params = [("paddedReference", "[B"), ("offsetForRefIntoEvent", "I"), ("errorBase", "B")]
    scopes = u2(len(params)) + b"".join(u2(0) + u2(len(body)) + u2(pool.utf(name))
                                         + u2(pool.utf(sig)) + u2(slot)
                                         for slot, (name, sig) in enumerate(params))
    frames = u2(1) + bytes((64 + ret, 3))  # same locals, one double on the stack
    attrs = [attr(pool.utf("LineNumberTable"), line_table),
             attr(pool.utf("LocalVariableTable"), scopes),
             attr(pool.utf("StackMapTable"), frames)]
    return u2(6) + u2(3) + u4(len(body)) + body + u2(0) + u2(len(attrs)) + b"".join(attrs), [method]


def targets():
    return {("computeForwardHomopolymerAdjustment", DESC): partial(adjustment, False),
            ("computeReverseHomopolymerAdjustment", DESC): partial(adjustment, True)}
