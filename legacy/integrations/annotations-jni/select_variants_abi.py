"""Keep Java attribute conversions and exceptional paths at their released lines."""
from native_overlay import Reader, attr, u2, u4

OWNER = "org/broadinstitute/hellbender/tools/walkers/variantutils/SelectVariants"
METHOD = ("getReorderedAttributes", "(Ljava/lang/Object;[I)Ljava/lang/Object;")


def reorder(pool, content, owner, bridge):
    source = Reader(content)
    stack, locals_ = source.u2(), source.u2()
    body = source.take(source.u4())
    if len(body) != 109 or body[61:66] != bytes.fromhex("2c b8 0595 2d") or source.u2():
        raise ValueError("Unexpected pinned SelectVariants attribute reordering")
    binding = ("reorderedSelectAttributes", "([Ljava/lang/Object;[I)Ljava/lang/Object;")
    # The existing branches to 61 arrive after the original conversion to Object[].
    # An empty mapping has no indices to validate or copy. The pinned JDK
    # collector returns a fresh, mutable, default-capacity ArrayList. Do this
    # after the original virtual token conversion, just as the release does.
    empty = (bytes.fromhex("2c be 9a 000b bb") + u2(pool.clazz("java/util/ArrayList"))
             + bytes.fromhex("59 b7") + u2(pool.method("java/util/ArrayList", "<init>", "()V")) + b"\xb0")
    select = bytes.fromhex("2d 2c b8") + u2(pool.method(bridge, *binding))
    select += bytes.fromhex("59 c6 0004 b0 57")
    prefix = empty + select
    code = body[:61] + prefix + body[61:]
    def moved(start):
        return start if start <= 61 else start + len(prefix)
    tables = []
    for _ in range(source.u2()):
        name = source.u2()
        data = source.take(source.u4())
        s = Reader(data)
        if pool.utf8[name] == b"LineNumberTable":
            rows = [u2(moved(s.u2())) + s.take(2) for _ in range(s.u2())]
            data = u2(len(rows)) + b"".join(rows)
        elif pool.utf8[name] in (b"LocalVariableTable", b"LocalVariableTypeTable"):
            rows = []
            for _ in range(s.u2()):
                start, length = s.u2(), s.u2()
                rows.append(u2(moved(start)) + u2(moved(start + length) - moved(start)) + s.take(6))
            data = u2(len(rows)) + b"".join(rows)
        elif pool.utf8[name] == b"StackMapTable":
            count = s.u2()
            # The final original frame is at 61 with the tokens local in slot 3.
            # The nonempty branch starts with an empty stack. The original
            # exceptional fallback receives the null sentinel on the stack.
            frames = bytes([len(empty) - 1, 64 + len(select) - 2, 7]) + u2(pool.clazz("java/lang/Object"))
            data = u2(count + 2) + data[2:] + frames
        tables.append(attr(name, data))
    return (u2(stack) + u2(locals_) + u4(len(code)) + code + u2(0)
            + u2(len(tables)) + b"".join(tables)), [binding]
