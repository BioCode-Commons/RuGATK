"""Add a guarded native path to a void Java 17 method, retaining its original failure path."""
from class_overlay import Reader, attr, u2, u4

def verification(r, shift):
    tag=r.u1()
    return bytes([tag])+ (u2(r.u2()+(shift if tag==8 else 0)) if tag in (7,8) else b"")

def stack_maps(blob, shift):
    r=Reader(blob);frames=[];n=r.u2()
    for i in range(n):
        t=r.u1();tail=b""
        if t<64: kind="same";delta=t
        elif t<128: kind="item";delta=t-64;tail=verification(r,shift)
        else:
            delta=r.u2();kind=t
            if t==247:kind="item";tail=verification(r,shift)
            elif t==251:kind="same"
            elif 252<=t<=254:tail=b"".join(verification(r,shift) for _ in range(t-251))
            elif t==255:
                for _ in range(2):
                    count=r.u2();tail+=u2(count)+b"".join(verification(r,shift) for _ in range(count))
            elif t not in (248,249,250):raise ValueError(f"Unknown verification frame {t}")
        if i==0 and delta==0:
            if kind!="same":raise ValueError("Unexpected initial method locals")
            continue
        if i==0:delta-=1
        if kind=="same":out=bytes([delta]) if delta<64 else bytes([251])+u2(delta)
        elif kind=="item":out=(bytes([64+delta]) if delta<64 else bytes([247])+u2(delta))+tail
        else:out=bytes([kind])+u2(delta)+tail
        frames.append(out)
    return u2(1+len(frames))+bytes([shift])+b"".join(frames)

def prefix_code(pool,original,prefix,stack):
    r=Reader(original);original_stack=r.u2();locals_=r.u2()
    body=r.take(r.u4());prefix=b"\x00"*((-len(prefix))%4)+prefix;shift=len(prefix)
    handlers=[]
    for _ in range(r.u2()):
        handlers.append(b"".join(u2(r.u2()+shift) for _ in range(3))+u2(r.u2()))
    attrs=[];had_maps=False
    for _ in range(r.u2()):
        k=r.u2();v=r.take(r.u4());kind=pool.utf8[k]
        if kind==b"StackMapTable":v=stack_maps(v,shift);had_maps=True
        elif kind in (b"LineNumberTable",b"LocalVariableTable",b"LocalVariableTypeTable"):
            rows=Reader(v);count=rows.u2();stride=2 if kind==b"LineNumberTable" else 8
            v=u2(count)+b"".join(u2(rows.u2()+shift)+rows.take(stride) for _ in range(count))
        else:raise ValueError(f"Unhandled original code metadata {kind!r}")
        attrs.append(attr(k,v))
    if not had_maps:attrs.append(attr(pool.utf("StackMapTable"),u2(1)+bytes([shift])))
    out=u2(max(original_stack,stack))+u2(locals_)+u4(shift+len(body))+prefix+body
    return attr(pool.utf("Code"),out+u2(len(handlers))+b"".join(handlers)+u2(len(attrs))+b"".join(attrs))
