"""Keep the locked HTSJDK getters, JDK stream contracts and original Integer unboxing sites."""
from filtering_output_stats_abi import straight
from native_overlay import Reader, attr, u2


def predicate(pool, content, owner, bridge):
    code = Reader(content)
    code.take(4)
    original = code.take(code.u4())
    if owner.endswith("/BaseQualityFilter"):
        if len(original) != 22 or original[9:18] != bytes.fromhex("98 9c 0007 04 a7 0004 03"):
            raise ValueError("Unexpected base-quality comparison in the locked release")
        field, box, name, argument, line = 5, 18, "baseQualityArtifact", "qual", 24
    else:
        if len(original) != 30 or original[4:8] != bytes.fromhex("02 a4 0014"):
            raise ValueError("Unexpected read-position comparison in the locked release")
        field, box, name, argument, line = 13, 26, "readPositionArtifact", "readPos", 27
    binding = (name, "(ID)Z")
    compare = original[field:field + 4] + b"\xb8" + u2(pool.method(bridge, *binding))
    scopes = [(0, "this", "L" + owner + ";"), (1, argument, "Ljava/lang/Integer;")]
    if name == "baseQualityArtifact":
        return straight(pool, original[:4] + compare + original[box:], 3, 2, scopes, line), [binding]
    # The second Integer.intValue() and private field access are conditional
    # in the original stream lambda, including when instrumentation observes them.
    present = ("hasReadPosition", "(I)Z")
    first = original[:4] + b"\xb8" + u2(pool.method(bridge, *present))
    body = first + bytes.fromhex("99 0011") + original[8:12] + compare + bytes.fromhex("a7 0004 03") + original[box:]
    encoded = straight(pool, body, 3, 2, scopes, line)
    count = 10 + len(body)
    # pc 24 has an empty operand stack, pc 25 has a primitive boolean.
    frames = attr(pool.utf("StackMapTable"), bytes.fromhex("0002 18 40 01"))
    return encoded[:count] + u2(3) + encoded[count + 2:] + frames, [present, binding]


def targets(package):
    method = ("lambda$areAllelesArtifacts$0", "(Ljava/lang/Integer;)Ljava/lang/Boolean;")
    return {package + name: {method: predicate} for name in ("BaseQualityFilter", "ReadPositionFilter")}
