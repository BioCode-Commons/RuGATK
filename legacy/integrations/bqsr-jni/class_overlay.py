"""Replace selected Code attributes with typed calls, preserving the release class ABI."""
from struct import pack

u2 = lambda value: pack(">H", value)
u4 = lambda value: pack(">I", value)

class Reader:
    def __init__(self, data):
        self.data = data
        self.pos = 0

    def take(self, n):
        start = self.pos
        self.pos += n
        if self.pos > len(self.data):
            raise ValueError("Truncated class file")
        return self.data[start:self.pos]

    def u1(self): return self.take(1)[0]
    def u2(self): return int.from_bytes(self.take(2), "big")
    def u4(self): return int.from_bytes(self.take(4), "big")


class Pool:
    def __init__(self, r=None):
        self.count = 1
        self.raw = bytearray()
        self.utf8 = {}
        if r is None:
            return
        count = r.u2()
        start = r.pos
        sizes = {3:4,4:4,5:8,6:8,7:2,8:2,9:4,10:4,11:4,12:4,15:3,16:2,17:4,18:4,19:2,20:2}
        while self.count < count:
            tag = r.u1()
            if tag == 1:
                self.utf8[self.count] = r.take(r.u2())
            else:
                r.take(sizes[tag])
            self.count += 2 if tag in (5,6) else 1
        self.raw += r.data[start:r.pos]

    def emit(self): return u2(self.count) + self.raw

    def add(self, tag, value):
        i = self.count
        self.count += 1
        self.raw += bytes([tag]) + value
        return i

    def utf(self, value):
        raw = value.encode("ascii")
        for i, s in self.utf8.items():
            if raw == s: return i
        i = self.add(1, u2(len(raw)) + raw)
        self.utf8[i] = raw
        return i

    def clazz(self, name): return self.add(7, u2(self.utf(name)))
    def string(self, value): return self.add(8, u2(self.utf(value)))
    def method(self, owner, name, sig):
        target = self.clazz(owner)
        types = self.add(12, u2(self.utf(name)) + u2(self.utf(sig)))
        return self.add(10, u2(target) + u2(types))

BRIDGE = "org/broadinstitute/hellbender/rust/Bqsr"

def attr(name, value): return u2(name) + u4(len(value)) + value

def code(pool, body, locals_, stack, line=None):
    nested = b""
    if line is not None:
        nested = attr(pool.utf("LineNumberTable"), u2(1) + u2(0) + u2(line))
    return attr(pool.utf("Code"), u2(stack)+u2(locals_)+u4(len(body))+body+u2(0)+u2(bool(nested))+nested)

def signature(desc, static, owner):
    return desc if static else "(L" + owner + ";" + desc[1:]

def forwarding(pool, desc, static, owner, native, line, original):
    sig = signature(desc, static, owner)
    text = sig[1:sig.index(")")]
    body = bytearray()
    locals_ = 0
    while text:
        is_array = text.startswith("[")
        text = text.lstrip("[")
        kind = text[0]
        text = text[text.index(";")+1:] if kind == "L" else text[1:]
        kind = "L" if is_array else kind
        body.extend([{"L":0x19,"D":0x18,"I":0x15,"Z":0x15,"B":0x15}[kind],locals_])
        locals_ += 2 if kind == "D" else 1
    if line is None:
        from guarded_code import prefix_code
        assert sig.endswith(")V")
        sig = sig[:-1]+"Z"
        body += b"\xb8"+u2(pool.method(BRIDGE,native,sig))+b"\x99\x00\x04\xb1"
        return prefix_code(pool,original,bytes(body),locals_),sig
    body += b"\xb8" + u2(pool.method(BRIDGE,native,sig))
    body.append({"L":0xb0,"V":0xb1,"I":0xac,"Z":0xac,"B":0xac,"D":0xaf}[desc[desc.index(")")+1]])
    return code(pool,body,locals_,max(2,locals_),line),sig

def members(r, pool, table, owner):
    count = r.u2()
    out = bytearray(u2(count))
    for _ in range(count):
        start = r.pos
        flags,name,sig,nattr = (r.u2() for _ in range(4))
        out += r.data[start:r.pos]
        key = (pool.utf8[name].decode(),pool.utf8[sig].decode())
        for _ in range(nattr):
            kind = r.u2()
            content = r.take(r.u4())
            if key in table and pool.utf8[kind] == b"Code":
                new_name,line = table.pop(key)
                new_code,desc = forwarding(pool,key[1],bool(flags&8),owner,new_name,line,content)
                out += new_code
                yield new_name,desc
            else:
                out += attr(kind,content)
    return bytes(out)

def rewrite(data, owner, targets):
    r = Reader(data)
    version = r.take(8)
    p = Pool(r)
    start = r.pos
    r.take(6)
    r.take(2*r.u2())
    prefix = r.data[start:r.pos]
    declared = []
    def group(targets):
        m = members(r,p,targets,owner)
        while True:
            try: declared.append(next(m))
            except StopIteration as end: return end.value
    fields = group({})
    chosen = dict(targets)
    methods = group(chosen)
    if chosen: raise ValueError(f"Missing original methods in {owner}: {chosen}")
    return version + p.emit() + prefix + fields + methods + data[r.pos:], declared

def bridge(methods):
    p = Pool()
    this, parent = p.clazz(BRIDGE),p.clazz("java/lang/Object")
    path = p.string("gatk.rs.bqsr.library")
    prop = p.method("java/lang/System","getProperty","(Ljava/lang/String;)Ljava/lang/String;")
    load = p.method("java/lang/System","load","(Ljava/lang/String;)V")
    init = b"\x13"+u2(path)+b"\xb8"+u2(prop)+b"\xb8"+u2(load)+b"\xb1"
    decls = u2(8)+u2(p.utf("<clinit>"))+u2(p.utf("()V"))+u2(1)+code(p,init,0,1)
    for name,sig in methods:
        decls += u2(0x109)+u2(p.utf(name))+u2(p.utf(sig))+u2(0)
    return bytes.fromhex("cafebabe0000003d")+p.emit()+u2(0x31)+u2(this)+u2(parent)+u2(0)+u2(0)+u2(len(methods)+1)+decls+u2(0)
