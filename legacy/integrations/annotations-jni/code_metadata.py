"""Relocate metadata in pinned JVM methods with typed Rust calls."""
from native_overlay import Reader, attr, u2, u4


def with_metadata(pool, content, change):
    """Relocate source lines and variable scopes after typed primitive calls."""
    r = Reader(content)
    head = r.take(4)
    old = r.take(r.u4())
    code, offset, maps, bindings = change(old)
    if r.u2() != 0:
        raise ValueError("Unexpected exception handler in pinned annotation")
    attrs = []
    for _ in range(r.u2()):
        name = r.u2()
        data = r.take(r.u4())
        kind = pool.utf8[name]
        if kind == b"StackMapTable":
            data = u2(len(maps)) + b"".join(maps)
        elif kind == b"LineNumberTable":
            tab = Reader(data)
            rows = [u2(offset(tab.u2())) + tab.take(2) for _ in range(tab.u2())]
            data = u2(len(rows)) + b"".join(rows)
        elif kind in (b"LocalVariableTable", b"LocalVariableTypeTable"):
            tab = Reader(data)
            rows = []
            for _ in range(tab.u2()):
                pc, length = tab.u2(), tab.u2()
                start = offset(pc)
                end = offset(pc + length)
                rows.append(u2(start) + u2(end - start) + tab.take(6))
            data = u2(len(rows)) + b"".join(rows)
        attrs.append(attr(name, data))
    updated = head + u4(len(code)) + code + u2(0) + u2(len(attrs)) + b"".join(attrs)
    return updated, bindings
