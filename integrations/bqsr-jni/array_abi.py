"""Primitive-array marshaling for the BQSR JNI boundary; the read and covariate algorithms run in Rust."""
from class_overlay import Pool, code, u2
from struct import pack

OWNER="org/broadinstitute/hellbender/rust/BqsrArrays"
P="org/broadinstitute/hellbender/utils/recalibration/"
NEST="org/broadinstitute/hellbender/utils/collections/NestedIntegerArray"

class Instructions:
    def __init__(self,p):
        self.p=p;self.data=bytearray();self.labels={};self.fix=[]
    def emit(self,*b):self.data.extend(b)
    def label(self,n):self.labels[n]=len(self.data)
    def branch(self,op,dest):
        self.fix.append((len(self.data),dest));self.emit(op,0,0)
    def obj(self,i):self.emit(0x19,i)
    def integer(self,i):self.emit(0x15,i)
    def store_i(self,i):self.emit(0x36,i)
    def store_o(self,i):self.emit(0x3a,i)
    def inc(self,i,n):self.emit(0x84,i,n)
    def call(self,op,cls,name,desc):
        self.emit(op);self.data+=u2(self.p.method(cls,name,desc))
    def finish(self):
        for i,n in self.fix:self.data[i+1:i+3]=pack(">h",self.labels[n]-i)
        return bytes(self.data)

def matrix(p):
    # matrix(cube,n,flat,mode). Mode 0 validates distinct rows before preparing a write;
    # mode 1 publishes a previously validated frame; mode 2 reads current values, allowing aliases.
    a=Instructions(p);a.obj(0);a.branch(0xc6,"bad");a.obj(0);a.emit(0xbe,0x06);a.branch(0xa0,"bad")
    a.emit(0x01);a.store_o(9);a.integer(3);a.branch(0x9a,"begin")
    a.emit(0xbb);a.data+=u2(p.clazz("java/util/IdentityHashMap"));a.emit(0x59);a.call(0xb7,"java/util/IdentityHashMap","<init>","()V");a.store_o(9)
    a.label("begin");a.emit(3);a.store_i(4);a.emit(3);a.store_i(6)
    a.label("event");a.integer(4);a.emit(6);a.branch(0xa2,"ok")
    # Mode 3 reads the substitution plane. Indel planes are not touched by this caller.
    a.integer(3);a.emit(6);a.branch(0xa0,"plane");a.integer(4);a.branch(0x9a,"ok")
    a.label("plane");a.obj(0);a.integer(4);a.emit(0x32);a.store_o(7)
    a.obj(7);a.branch(0xc6,"bad");a.obj(7);a.emit(0xbe);a.integer(1);a.branch(0xa0,"bad");a.emit(3);a.store_i(5)
    a.label("offset");a.integer(5);a.integer(1);a.branch(0xa2,"next");a.obj(7);a.integer(5);a.emit(0x32);a.store_o(8)
    a.obj(8);a.branch(0xc6,"bad");a.obj(8);a.emit(0xbe,7);a.branch(0xa0,"bad")
    a.integer(3);a.branch(0x9a,"copy");a.obj(9);a.obj(8);a.obj(9);a.call(0xb6,"java/util/IdentityHashMap","put","(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;");a.branch(0xc7,"bad")
    a.label("copy");a.integer(3);a.emit(4);a.branch(0x9f,"write")
    a.obj(8);a.emit(3);a.obj(2);a.integer(6);a.branch(0xa7,"transfer")
    a.label("write");a.obj(2);a.integer(6);a.obj(8);a.emit(3)
    a.label("transfer");a.emit(7);a.call(0xb8,"java/lang/System","arraycopy","(Ljava/lang/Object;ILjava/lang/Object;II)V")
    a.inc(6,4);a.inc(5,1);a.branch(0xa7,"offset")
    a.label("next");a.inc(4,1);a.branch(0xa7,"event");a.label("bad");a.emit(3,0xac);a.label("ok");a.emit(4,0xac)
    return a.finish()

def replay(p):
    # Table, group, reported quality, optional key, event and raw quality form one native operation.
    a=Instructions(p);a.emit(3);a.store_i(3);a.emit(3);a.store_i(4)
    def item(offset):
        a.obj(1);a.integer(4)
        if offset:a.emit(3+offset,0x60)
        a.emit(0x2e)
    def observation():
        item(5);a.emit(0x91);a.obj(2);a.integer(3);a.emit(0x31);item(1);item(2)
    a.label("item");a.integer(3);a.obj(2);a.emit(0xbe);a.branch(0xa2,"done")
    item(0);a.emit(4);a.branch(0xa0,"special")
    a.obj(0);a.call(0xb6,P+"RecalibrationTables","getQualityScoreTable","()L"+NEST+";");observation();item(4)
    a.call(0xb8,P+"RecalUtils","incrementDatum3keys","(L"+NEST+";BDIII)V");a.branch(0xa7,"next")
    a.label("special");a.obj(0);item(0);a.call(0xb6,P+"RecalibrationTables","getTable","(I)L"+NEST+";");observation();item(3);item(4)
    a.call(0xb8,P+"RecalUtils","incrementDatum4keys","(L"+NEST+";BDIIII)V")
    a.label("next");a.inc(3,1);a.inc(4,6);a.branch(0xa7,"item");a.label("done");a.emit(0xb1)
    return a.finish()

def build():
    p=Pool();cls=p.clazz(OWNER);parent=p.clazz("java/lang/Object");methods=[]
    for name,sig,body,locals_,stack in [
        ("matrix","([[[II[II)Z",matrix(p),10,5),
        ("replay","(L"+P+"RecalibrationTables;[I[D)V",replay(p),5,12),
    ]:methods.append(u2(9)+u2(p.utf(name))+u2(p.utf(sig))+u2(1)+code(p,body,locals_,stack))
    # These helpers use only instructions available under the Java 5 verifier.
    return bytes.fromhex("cafebabe00000031")+p.emit()+u2(0x31)+u2(cls)+u2(parent)+u2(0)+u2(0)+u2(2)+b"".join(methods)+u2(0)
