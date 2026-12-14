"""Typed HTSJDK iteration and the final fields of the public genotype-count data class."""
from functools import partial
from native_overlay import Pool, Reader, attr, code, rewrite, u2, u4

ACCESS = "org/rugatk/bindings/GenotypeCountAccess"
COUNTS = "org/broadinstitute/hellbender/utils/GenotypeCounts"


def fields(which, layout, pool, original, owner, _bridge):
    def field(name):
        info = pool.add(12, u2(pool.utf(name)) + u2(pool.utf("D")))
        return u2(pool.add(9, u2(pool.clazz(owner)) + u2(info)))

    if which == "<init>":
        body = b"\x2a\xb7" + u2(pool.method("java/lang/Object", "<init>", "()V"))
        # Three 64-bit arguments occupy local slots 1, 3, and 5.
        for (name, _), load in zip(layout, [b"\x27", b"\x29", b"\x18\x05"], strict=True):
            body += b"\x2a" + load + b"\xb5" + field(name)
        body += b"\xb1"
    else:
        body = b"\x2a\xb4" + field(which) + b"\xaf"
    # The new methods have exactly the original instruction boundaries. Keep debug information.
    r = Reader(original)
    header = r.take(8)
    length = int.from_bytes(header[4:], "big")
    if length != len(body):
        raise ValueError("Unexpected pinned GenotypeCounts method")
    r.take(length)
    return header + body + original[r.pos:], []


def count_class(data, bridge, rows):
    layout = [row.split() for row in rows]
    targets = {("<init>", "(DDD)V"): partial(fields, "<init>", layout)}
    for name, getter in layout:
        targets[(getter, "()D")] = partial(fields, name, layout)
    return rewrite(data, COUNTS, targets, bridge)

# Primitive transport only. The Rust fold implements the five contribution cases.
def accessors(bridge):
    p = Pool()
    this, parent = p.clazz(ACCESS), p.clazz("java/lang/Object")
    append_sig = "([DDDDI)[D"
    append = b"\xb8" + u2(p.method(ACCESS, "append", append_sig))
    flush = b"\xb8" + u2(p.method(bridge, "flushDiploidCounts", "([D)V"))
    copy = b"\xb8" + u2(p.method("java/util/Arrays", "copyOf", "([DI)[D"))
    # Local 8 is the number of rows and 9 their next write offset.
    body = bytearray.fromhex("2a 06 31 8e 36 08")
    # Expand only on a second contribution. A full 256-row batch is still
    # folded in Rust before the next row, with the same running sums.
    grow = bytes.fromhex("2a 11 04 04") + copy + b"\x4b"
    room = bytes.fromhex("2a be 10 08 a0") + u2(3 + len(grow)) + grow
    body.extend(bytes.fromhex("15 08 99") + u2(3 + len(room)) + room)
    body.extend(bytes.fromhex("15 08 05 78 07 60 36 09"))
    for i, load in enumerate([b"\x27", b"\x29", b"\x18\x05", b"\x15\x07\x87"]):
        body.extend(b"\x2a\x15\x09")
        if i:
            body.extend(bytes([3+i, 0x60]))
        body.extend(load + b"\x52")
    body.extend(bytes.fromhex("2a 06 15 08 04 60 87 52 15 08 11 00 ff a0 00 07 2a") + flush + b"\x2a\xb0")
    methods = [("append", append_sig, body, 10, 5)]
    for name, kind in [("ref", 2), ("uninformative", 3), ("nonref", 4)]:
        methods.append((name, "([D)[D", bytes([0x2a, 0x0e, 0x0e, 0x0e, 3+kind]) + append + b"\xb0", 1, 8))
    methods.append(("quality", "([DDD)[D", bytes.fromhex("2a 27 29 0e 08") + append + b"\xb0", 5, 8))
    members = b"".join(u2(0x1009)+u2(p.utf(n))+u2(p.utf(d))+u2(1)+code(p,b,locals_,stack)
                       for n,d,b,locals_,stack in methods)
    # These private transport methods can use legacy JVM verification.
    return (bytes.fromhex("cafebabe00000031")+p.emit()+u2(0x31)+u2(this)+u2(parent)+
            u2(0)+u2(0)+u2(len(methods))+members+u2(0))


def buffer_frames(raw, pool):
    # Keep original branch targets and all live application locals. The compiler's
    # inlined idxAA/idxAB/idxBB constants in slots 3..5 supply three scratch slots.
    r = Reader(raw)
    count = r.u2()
    out = bytearray(u2(count))
    def item():
        tag = r.u1()
        return bytes([tag])+(r.take(2) if tag in (7,8) else b"")
    for _ in range(count):
        tag = r.u1()
        out.append(tag)
        if tag >= 247:
            out.extend(r.take(2))
        if 64 <= tag <= 127 or tag == 247:
            out.extend(item())
        elif 252 <= tag <= 254:
            out.extend(b"".join(item() for _ in range(tag-251)))
        elif tag == 255:
            n = r.u2()
            types = [item() for _ in range(n)]
            if types[2:6] != [b"\x01"]*4:
                raise ValueError("Unexpected pinned genotype-count local types")
            types[3:6] = [b"\x07"+u2(pool.clazz("[D")),b"\x00",b"\x00"]
            out.extend(u2(n)+b"".join(types))
            n = r.u2()
            out.extend(u2(n)+b"".join(item() for _ in range(n)))
    if r.pos != len(raw):
        raise ValueError("Unexpected pinned stack-map payload")
    return out


def balanced_counts(pool, content, owner, bridge):
    r = Reader(content)
    max_stack, locals_count, length = r.u2(),r.u2(),r.u4()
    body = bytearray(r.take(length))
    if length != 509 or body[14:22] != bytes.fromhex("03 3e 04 36 04 05 36 05"):
        raise ValueError("Unexpected pinned GenotypeUtils traversal")
    def replace(start,end,data):
        if len(data)>end-start:
            raise ValueError("Primitive transfer exceeds pinned instruction block")
        body[start:end] = data + bytes(end-start-len(data))
    def invoke(name,desc):
        return b"\xb8" + u2(pool.method(ACCESS,name,desc))
    # Preserve every externally observable HTSJDK call, helpful NPE and source line.
    replace(14,22,bytes.fromhex("10 08 bc 07 4e"))  # four running fields and one row
    for start,end,name in [(98,104,"ref"),(115,139,"uninformative"),(260,266,"nonref")]:
        replace(start,end,b"\x2d"+invoke(name,"([D)[D")+b"\x4e")
    replace(142,144,b"\x2d")
    # Slide the second GQ expression back one byte within line 76. Both
    # virtual getGQ calls retain their order and their individual source line.
    second_quality = bytes(body[158:169])
    replace(153,172,bytes(4)+second_quality+invoke("quality","([DDD)[D")+b"\x4e")
    replace(415,492,bytes.fromhex("2d 18 10 18 12 18 14 1c")+invoke("append","([DDDDI)[D")+b"\x4e")
    target=("finishDiploidCounts","([D)L"+COUNTS+";")
    # Finish the same Rust fold in the private array and construct the return
    # value at GATK's own new/invokespecial sites, using its class loader.
    if body[495] != 0xbb or body[498] != 0x59 or body[505] != 0xb7 or body[508] != 0xb0:
        raise ValueError("Unexpected pinned GenotypeCounts constructor")
    flush = b"\xb8" + u2(pool.method(bridge, "flushDiploidCounts", "([D)V"))
    body[499:505] = b"\x2d" + flush + bytes.fromhex("2d 03 31 2d 04 31 2d 05 31")
    if r.u2():
        raise ValueError("Unexpected exception table in pinned traversal")
    attrs=[]
    for _ in range(r.u2()):
        name=r.u2()
        data=r.take(r.u4())
        if pool.utf8[name]==b"StackMapTable":
            data=buffer_frames(data,pool)
        elif pool.utf8[name] in (b"LocalVariableTable", b"LocalVariableTypeTable"):
            rows=Reader(data)
            entries=[rows.take(10) for _ in range(rows.u2())]
            # These compiler-inlined constants have no live Java values after binding the buffer.
            kept=[row for row in entries if int.from_bytes(row[-2:],"big") not in (3,4,5)]
            for i, row in enumerate(kept):
                start, size = int.from_bytes(row[:2], "big"), int.from_bytes(row[2:4], "big")
                if start + size == length:
                    kept[i] = row[:2] + u2(len(body) - start) + row[4:]
            data=u2(len(kept))+b"".join(kept)
        attrs.append(attr(name,data))
    return (u2(max(8,max_stack))+u2(locals_count)+u4(len(body))+body+u2(0)+u2(len(attrs))+
            b"".join(attrs)), [("flushDiploidCounts","([D)V"),target]


def approximate_diploid(pool, content, _owner, bridge):
    """Keep original calls, validations, integer multiplication and JVM allocation sites."""
    r = Reader(content)
    max_stack, locals_count, length = r.u2(), r.u2(), r.u4()
    old = r.take(length)
    if length != 134 or old[44:46] != bytes.fromhex("05 1b") or old[49:53] != bytes.fromhex("bc 0a 3a 05"):
        raise ValueError("Unexpected pinned GQ approximation bytecode")
    native = ("approximateDiploidPls", "([III)V")
    transfer = bytes.fromhex("19 05 1d 15 04 b8") + u2(pool.method(bridge, *native))
    # Leave the original HTSJDK return call at PC 125. Only the GATK-owned PL loop is replaced.
    body = old[:53] + transfer + bytes(125-53-len(transfer)) + old[125:]
    if r.u2():
        raise ValueError("Unexpected GQ approximation exception handlers")
    attributes = []
    for _ in range(r.u2()):
        name = r.u2()
        data = r.take(r.u4())
        if pool.utf8[name] == b"StackMapTable":
            # PCs 12 and 13 are the only live branch targets after removing the iterator.
            if not data.startswith(bytes.fromhex("00 07 0c 40 01")):
                raise ValueError("Unexpected pinned GQ approximation frames")
            data = bytes.fromhex("00 02 0c 40 01")
        elif pool.utf8[name] == b"LocalVariableTable":
            rows = Reader(data)
            kept = [row for _ in range(rows.u2()) if (row := rows.take(10))[-2:] != u2(7)]
            data = u2(len(kept)) + b"".join(kept)
        attributes.append(attr(name, data))
    return (u2(max_stack)+u2(locals_count)+u4(length)+body+u2(0)+u2(len(attributes))+
            b"".join(attributes)), [native]
