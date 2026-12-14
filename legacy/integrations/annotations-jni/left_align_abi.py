"""Execute public List/Stream callbacks in the released LeftAlignAndTrimVariants.apply frame."""
from native_overlay import Pool, Reader, attr, u2, u4


def capability_name(owner):
    return owner + "$RuGATKStreamABI"


def capability_field(pool, owner):
    desc = pool.add(12, u2(pool.utf("available")) + u2(pool.utf("Z")))
    return pool.add(9, u2(pool.clazz(capability_name(owner))) + u2(desc))


def capability_class(owner, bridge):
    """Resolve the symbol once, before touching the input or invoking a user callback."""
    p = Pool()
    this, parent = p.clazz(capability_name(owner)), p.clazz("java/lang/Object")
    field = u2(0x18) + u2(p.utf("available")) + u2(p.utf("Z")) + u2(0)
    setter = b"\xb3" + u2(capability_field(p, owner))
    # Keep System.load errors from the bindings initializer outside the missing-symbol handler.
    initialize = (b"\x13" + u2(p.string(bridge.replace("/", "."))) + b"\xb8"
                  + u2(p.method("java/lang/Class", "forName", "(Ljava/lang/String;)Ljava/lang/Class;"))
                  + b"\x57")
    probe = b"\xb8" + u2(p.method(bridge, "leftAlignStreamABI", "()Z"))
    check = initialize + probe + setter + b"\xb1"
    handler = len(check)
    check += b"\x57\x03" + setter + b"\xb1"
    error = u2(p.clazz("java/lang/UnsatisfiedLinkError"))
    traps = u2(1) + u2(len(initialize)) + u2(len(initialize) + len(probe)) + u2(handler) + error
    stackmap = attr(p.utf("StackMapTable"), u2(1) + bytes([64 + handler, 7]) + error)
    code = attr(p.utf("Code"), u2(1) + u2(0) + u4(len(check)) + check + traps + u2(1) + stackmap)
    init = u2(8) + u2(p.utf("<clinit>")) + u2(p.utf("()V")) + u2(1) + code
    return (bytes.fromhex("cafebabe0000003d") + p.emit() + u2(0x1030) + u2(this) + u2(parent)
            + u2(0) + u2(1) + field + u2(1) + init + u2(0))


def apply(pool, content, owner, bridge):
    source = Reader(content)
    stack, locals_ = source.u2(), source.u2()
    original = source.take(source.u4())
    if len(original) != 332 or source.u2() != 0 or original[328:] != bytes.fromhex("a7ff01b1"):
        raise ValueError("Unexpected locked LeftAlignAndTrimVariants.apply traversal")

    variant = "Lhtsjdk/variant/variantcontext/VariantContext;"
    reference = "Lorg/broadinstitute/hellbender/engine/ReferenceContext;"
    split = ("leftAlignVariants", "(L" + owner + ";" + variant + ")Ljava/util/List;")
    write = ("leftAlignWrite", "(L" + owner + ";" + variant + reference + "I)V")
    legacy = ("leftAlignApply", "(L" + owner + ";" + variant +
              "Lorg/broadinstitute/hellbender/engine/ReadsContext;" + reference +
              "Lorg/broadinstitute/hellbender/engine/FeatureContext;)V")
    # The middle includes the release's getIndelLengths, null guard, lambda factories,
    # map, max, Optional.orElse, cast and unboxing, with the original local-variable slots.
    # An older installed .so implements the existing five-argument native entry only.
    fallback = bytes.fromhex("2a2b2c2d1904b8") + u2(pool.method(bridge, *legacy)) + b"\xb1"
    gate = b"\xb2" + u2(capability_field(pool, owner)) + b"\x9a" + u2(3 + len(fallback)) + fallback
    begin = gate + b"\x2a\x2b\xb8" + u2(pool.method(bridge, *split)) + b"\x3a\x05"
    end = bytes.fromhex("2a19072d1509b8") + u2(pool.method(bridge, *write))
    body = bytearray(begin + original[64:153] + end + original[328:])

    def pc(old):
        if old == 0:
            return 0
        if 64 <= old <= 153:
            return len(begin) + old - 64
        if 328 <= old <= 332:
            return len(begin) + 89 + len(end) + old - 328
        raise ValueError(f"Unused upstream bytecode offset {old}")

    for branch, target in [(80, 331), (328, 73)]:
        at = pc(branch)
        body[at+1:at+3] = (pc(target) - at).to_bytes(2, "big", signed=True)

    def obj(name):
        return b"\x07" + u2(pool.clazz(name))

    frames = (u2(5) + bytes([len(gate)]) + b"\xfd" + u2(pc(73) - len(gate) - 1) + obj("java/util/List") + obj("java/util/Iterator")
              + b"\xfd" + u2(pc(111)-pc(73)-1) + obj(variant[1:-1]) + obj("java/util/List")
              + bytes([64+pc(151)-pc(111)-1, 1]) + b"\xf9" + u2(pc(331)-pc(151)-1))
    metadata = []
    for _ in range(source.u2()):
        kind = source.u2()
        data = source.take(source.u4())
        rows = Reader(data)
        if pool.utf8[kind] == b"StackMapTable":
            data = frames
        elif pool.utf8[kind] == b"LineNumberTable":
            entries = [(rows.u2(), rows.u2()) for _ in range(rows.u2())]
            kept = [u2(pc(at))+u2(line) for at, line in entries if at in (0,64,95,102,153,328,331)]
            data = u2(len(kept)) + b"".join(kept)
        elif pool.utf8[kind] in (b"LocalVariableTable", b"LocalVariableTypeTable"):
            kept = []
            for _ in range(rows.u2()):
                start, length, rest = rows.u2(), rows.u2(), rows.take(6)
                if start in (0,64,95,102,153):
                    kept.append(u2(pc(start)) + u2(pc(start+length)-pc(start)) + rest)
            data = u2(len(kept)) + b"".join(kept)
        metadata.append(attr(kind, data))
    return (u2(stack) + u2(locals_) + u4(len(body)) + body + u2(0) +
            u2(len(metadata)) + b"".join(metadata)), [legacy, split, write, ("leftAlignStreamABI", "()Z")]
