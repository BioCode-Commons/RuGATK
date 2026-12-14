//! Emit the Java 17 linkage for the optional Rust scalar Smith-Waterman implementation.
#[path = "../../../jvm-abi/class.rs"]
pub mod class;
use class::Class;
use std::{fs, io, path::Path};

const OWNER: &str = "org/broadinstitute/hellbender/utils/smithwaterman/SmithWatermanJavaAligner";
const API: &str = "org/broadinstitute/hellbender/utils/smithwaterman/SmithWatermanAligner";
const ALIGNMENT: &str = "org/broadinstitute/hellbender/utils/smithwaterman/SmithWatermanAlignment";
const PARAMS: &str = "org/broadinstitute/gatk/nativebindings/smithwaterman/SWParameters";
const STRATEGY: &str = "org/broadinstitute/gatk/nativebindings/smithwaterman/SWOverhangStrategy";
const OP: &str = "htsjdk/samtools/CigarOperator";
const CIGAR: &str = "Lhtsjdk/samtools/Cigar;";
const SWITCH: &str =
    "$SwitchMap$org$broadinstitute$gatk$nativebindings$smithwaterman$SWOverhangStrategy";
const BRIDGE: &str = "org/broadinstitute/hellbender/utils/smithwaterman/RustScalarLinkage";
const SOURCE: &str = "SmithWatermanJavaAligner.java";

struct Code(Vec<u8>);
impl Code {
    fn new() -> Self {
        Self(Vec::new())
    }
    fn ins(&mut self, bytes: &[u8]) {
        self.0.extend(bytes)
    }
    fn operand(&mut self, op: u8, index: u16) {
        self.0.push(op);
        self.0.extend(index.to_be_bytes());
    }
    fn class(&mut self, c: &mut Class, op: u8, name: &str) {
        self.operand(op, c.class(name));
    }
    fn method(&mut self, c: &mut Class, op: u8, owner: &str, name: &str, sig: &str) {
        let cl = c.class(owner);
        self.operand(op, c.reference(cl, name, sig));
    }
    fn field(&mut self, c: &mut Class, op: u8, owner: &str, name: &str, sig: &str) {
        let cl = c.class(owner);
        self.operand(op, c.field_ref(cl, name, sig));
    }
    fn line(&self, lines: &mut Vec<(u16, u16)>, line: u16) {
        lines.push((self.0.len() as u16, line));
    }
}
fn inner(c: &mut Class, switches: bool, result: bool, lookup: bool) {
    let mut rows = Vec::new();
    rows.push(u16::from(switches) + u16::from(result) + u16::from(lookup));
    if switches {
        rows.extend([c.class(&format!("{OWNER}$1")), 0, 0, 8]);
    }
    if result {
        rows.extend([
            c.class(&format!("{OWNER}$Result")),
            c.class(OWNER),
            c.utf("Result"),
            0x001a,
        ]);
    }
    if lookup {
        rows.extend([
            c.class("java/lang/invoke/MethodHandles$Lookup"),
            c.class("java/lang/invoke/MethodHandles"),
            c.utf("Lookup"),
            0x0019,
        ]);
    }
    c.attribute("InnerClasses", &rows);
}
fn switch_class(dir: &Path) -> io::Result<()> {
    let name = format!("{OWNER}$1");
    let mut c = Class::new(&name, "java/lang/Object", &[]);
    c.access_flags(0x1020);
    c.source_file(SOURCE);
    let owner = c.class(OWNER);
    c.attribute("NestHost", &[owner]);
    c.attribute("EnclosingMethod", &[owner, 0]);
    inner(&mut c, true, false, false);
    c.field(0x1018, SWITCH, "[I", None);
    let mut b = Code::new();
    b.method(
        &mut c,
        0xb8,
        STRATEGY,
        "values",
        &format!("()[L{STRATEGY};"),
    );
    b.ins(&[0xbe, 0xbc, 10]);
    b.field(&mut c, 0xb3, &name, SWITCH, "[I");
    for (i, v) in ["SOFTCLIP", "IGNORE", "INDEL", "LEADING_INDEL"]
        .iter()
        .enumerate()
    {
        b.field(&mut c, 0xb2, &name, SWITCH, "[I");
        b.field(&mut c, 0xb2, STRATEGY, v, &format!("L{STRATEGY};"));
        b.method(&mut c, 0xb6, STRATEGY, "ordinal", "()I");
        b.ins(&[0x04 + i as u8, 0x4f]);
    }
    b.ins(&[0xb1]);
    c.bytecode(8, "<clinit>", "()V", (3, 0), b.0, &[(0, 33)]);
    c.write(dir, "SmithWatermanJavaAligner$1")
}
fn result_class(dir: &Path) -> io::Result<()> {
    let name = format!("{OWNER}$Result");
    let mut c = Class::new(&name, "java/lang/Record", &[ALIGNMENT]);
    c.access_flags(0x0030);
    c.source_file(SOURCE);
    let owner = c.class(OWNER);
    c.attribute("NestHost", &[owner]);
    inner(&mut c, false, true, true);
    let cols = [("getCigar", CIGAR), ("getAlignmentOffset", "I")];
    let mut rec = vec![2];
    let mut field_handles = vec![];
    for (field, ty) in cols {
        c.field(0x12, field, ty, None);
        rec.extend([c.utf(field), c.utf(ty), 0]);
        let cl = c.class(&name);
        let f = c.field_ref(cl, field, ty);
        field_handles.push(c.method_handle(1, f));
    }
    c.attribute("Record", &rec);
    let mut b = Code::new();
    b.ins(&[0x2a]);
    b.method(&mut c, 0xb7, "java/lang/Record", "<init>", "()V");
    b.ins(&[0x2a, 0x2b]);
    b.field(&mut c, 0xb5, &name, "getCigar", CIGAR);
    b.ins(&[0x2a, 0x1c]);
    b.field(&mut c, 0xb5, &name, "getAlignmentOffset", "I");
    b.ins(&[0xb1]);
    c.bytecode(
        2,
        "<init>",
        &format!("({CIGAR}I)V"),
        (2, 3),
        b.0,
        &[(0, 57)],
    );
    c.parameters(&["getCigar", "getAlignmentOffset"]);
    let bm = c.class("java/lang/runtime/ObjectMethods");
    let method=c.reference(bm,"bootstrap","(Ljava/lang/invoke/MethodHandles$Lookup;Ljava/lang/String;Ljava/lang/invoke/TypeDescriptor;Ljava/lang/Class;Ljava/lang/String;[Ljava/lang/invoke/MethodHandle;)Ljava/lang/Object;");
    let bootstrap = c.method_handle(6, method);
    let cl = c.class(&name);
    let names = c.string("getCigar;getAlignmentOffset");
    c.attribute(
        "BootstrapMethods",
        &[
            1,
            bootstrap,
            4,
            cl,
            names,
            field_handles[0],
            field_handles[1],
        ],
    );
    for (method, args, ret, opcode) in [
        ("toString", "", "Ljava/lang/String;", 0xb0),
        ("hashCode", "", "I", 0xac),
        ("equals", "Ljava/lang/Object;", "Z", 0xac),
    ] {
        let mut body = Code::new();
        body.ins(&[0x2a]);
        if !args.is_empty() {
            body.ins(&[0x2b]);
        }
        let call = c.invokedynamic(method, &format!("(L{name};{args}){ret}"), 0);
        body.operand(0xba, call);
        body.ins(&[0, 0, opcode]);
        let slots = 1 + u16::from(!args.is_empty());
        c.bytecode(
            0x11,
            method,
            &format!("({args}){ret}"),
            (slots, slots),
            body.0,
            &[(0, 57)],
        );
    }
    for (field, ty) in cols {
        let mut b = Code::new();
        b.ins(&[0x2a]);
        b.field(&mut c, 0xb4, &name, field, ty);
        b.ins(&[if ty == "I" { 0xac } else { 0xb0 }]);
        c.bytecode(1, field, &format!("(){ty}"), (1, 1), b.0, &[(0, 57)]);
    }
    c.write(dir, "SmithWatermanJavaAligner$Result")
}
fn emit(dir: &Path) -> io::Result<()> {
    fs::create_dir_all(dir)?;
    switch_class(dir)?;
    result_class(dir)?;
    let mut c = Class::new(OWNER, "java/lang/Object", &[API]);
    c.set_final();
    c.source_file(SOURCE);
    inner(&mut c, true, true, false);
    let nested = [
        2,
        c.class(&format!("{OWNER}$1")),
        c.class(&format!("{OWNER}$Result")),
    ];
    c.attribute("NestMembers", &nested);
    let singleton = format!("L{OWNER};");
    let ops = format!("[L{OP};");
    c.field(0x1a, "OPERATORS", &ops, None);
    c.field(0x1a, "INSTANCE", &singleton, None);
    let mut b = Code::new();
    b.ins(&[0x2a]);
    b.method(&mut c, 0xb7, "java/lang/Object", "<init>", "()V");
    b.operand(0x13, c.string("gatk.rs.sw.library"));
    b.method(
        &mut c,
        0xb8,
        "java/lang/System",
        "getProperty",
        "(Ljava/lang/String;)Ljava/lang/String;",
    );
    b.operand(
        0x13,
        c.string("supply the absolute Rust SW library path via -Dgatk.rs.sw.library"),
    );
    b.method(
        &mut c,
        0xb8,
        "java/util/Objects",
        "requireNonNull",
        "(Ljava/lang/Object;Ljava/lang/String;)Ljava/lang/Object;",
    );
    b.class(&mut c, 0xc0, "java/lang/String");
    b.method(
        &mut c,
        0xb8,
        "java/lang/System",
        "load",
        "(Ljava/lang/String;)V",
    );
    let end = b.0.len() as u16;
    b.ins(&[0xb1]);
    c.bytecode(
        2,
        "<init>",
        "()V",
        (2, 1),
        b.0,
        &[(0, 19), (4, 20), (end, 22)],
    );
    let mut b = Code::new();
    b.field(&mut c, 0xb2, OWNER, "INSTANCE", &singleton);
    b.ins(&[0xb0]);
    c.bytecode(
        9,
        "getInstance",
        &format!("(){singleton}"),
        (1, 0),
        b.0,
        &[(0, 25)],
    );
    let align_sig = format!("([B[BL{PARAMS};L{STRATEGY};)L{ALIGNMENT};");
    let finish_sig = format!("([I)L{ALIGNMENT};");
    let mut b = Code::new();
    let mut lines = vec![];
    let mut frames = Vec::new();
    b.line(&mut lines, 63);
    b.class(&mut c, 0xbb, "java/lang/String");
    b.ins(&[0x59, 0x2b]);
    b.method(&mut c, 0xb7, "java/lang/String", "<init>", "([B)V");
    b.ins(&[0x57]);
    b.line(&mut lines, 65);
    b.ins(&[0x2b, 0x2c]);
    b.method(&mut c, 0xb8, BRIDGE, "missingSequence", "([B[B)Z");
    let skip = b.0.len();
    b.ins(&[0x99, 0, 0]);
    b.line(&mut lines, 66);
    b.class(&mut c, 0xbb, "java/lang/IllegalArgumentException");
    b.ins(&[0x59]);
    b.operand(
        0x13,
        c.string("Non-null, non-empty sequences are required for the Smith-Waterman calculation"),
    );
    b.method(
        &mut c,
        0xb7,
        "java/lang/IllegalArgumentException",
        "<init>",
        "(Ljava/lang/String;)V",
    );
    b.ins(&[0xbf]);
    let pc = b.0.len();
    b.0[skip + 1..skip + 3].copy_from_slice(&((pc - skip) as u16).to_be_bytes());
    frames.push(pc as u16);
    for (load, line) in [(&[0x2d][..], 68), (&[0x19, 4][..], 69)] {
        b.line(&mut lines, line);
        b.ins(load);
        let skip = b.0.len();
        b.ins(&[0xc7, 0, 0]);
        b.method(&mut c, 0xb8, BRIDGE, "nullParameter", "()V");
        let pc = b.0.len();
        b.0[skip + 1..skip + 3].copy_from_slice(&((pc - skip) as u16).to_be_bytes());
        frames.push(pc as u16);
    }
    b.line(&mut lines, 33);
    b.field(&mut c, 0xb2, &format!("{OWNER}$1"), SWITCH, "[I");
    b.ins(&[0x19, 4]);
    b.method(&mut c, 0xb6, STRATEGY, "ordinal", "()I");
    b.ins(&[0x2e]);
    b.method(&mut c, 0xb8, BRIDGE, "strategyCode", "(I)I");
    b.ins(&[0x36, 5]);
    b.line(&mut lines, 39);
    b.ins(&[0x2b, 0x2c]);
    for (name, line) in [
        ("getMatchValue", 39),
        ("getMismatchPenalty", 40),
        ("getGapOpenPenalty", 40),
        ("getGapExtendPenalty", 41),
    ] {
        b.line(&mut lines, line);
        b.ins(&[0x2d]);
        b.method(&mut c, 0xb6, PARAMS, name, "()I");
    }
    b.ins(&[0x15, 5]);
    b.line(&mut lines, 39);
    b.method(&mut c, 0xb8, OWNER, "alignNative", "([B[BIIIII)[I");
    b.line(&mut lines, 42);
    b.method(&mut c, 0xb8, BRIDGE, "finish", &finish_sig);
    b.ins(&[0xb0]);
    c.code_with_frames(
        1,
        ("align", &align_sig),
        (7, 6),
        b.0,
        (None, &lines),
        &frames,
    );
    let mut b = Code::new();
    b.method(&mut c, 0xb8, BRIDGE, "close", "()V");
    b.ins(&[0xb1]);
    c.bytecode(1, "close", "()V", (0, 1), b.0, &[(0, 51)]);
    c.native(0xa, "alignNative", "([B[BIIIII)[I");
    c.native(0xa, "callsNative", "(I)J");
    let mut b = Code::new();
    b.ins(&[0x07]);
    b.class(&mut c, 0xbd, OP);
    for (i, name) in ["M", "I", "D", "S"].iter().enumerate() {
        b.ins(&[0x59, 0x03 + i as u8]);
        b.field(&mut c, 0xb2, OP, name, &format!("L{OP};"));
        b.ins(&[0x53]);
    }
    b.field(&mut c, 0xb3, OWNER, "OPERATORS", &ops);
    let start = b.0.len() as u16;
    b.class(&mut c, 0xbb, OWNER);
    b.ins(&[0x59]);
    b.method(&mut c, 0xb7, OWNER, "<init>", "()V");
    b.field(&mut c, 0xb3, OWNER, "INSTANCE", &singleton);
    b.ins(&[0xb1]);
    c.bytecode(8, "<clinit>", "()V", (4, 0), b.0, &[(0, 14), (start, 17)]);
    c.write(dir, "SmithWatermanJavaAligner")?;
    let mut helper = Class::new(BRIDGE, "java/lang/Object", &[]);
    helper.access_flags(0x0030);
    helper.native(8, "missingSequence", "([B[B)Z");
    helper.native(8, "throwNullParameter", "()V");
    let mut null = Code::new();
    null.method(&mut helper, 0xb8, BRIDGE, "throwNullParameter", "()V");
    null.ins(&[0xb1]);
    helper.bytecode(8, "nullParameter", "()V", (0, 0), null.0, &[]);
    helper.native(8, "strategyCode", "(I)I");
    helper.native(8, "finish", &finish_sig);
    helper.native(8, "close", "()V");
    helper.write(dir, "RustScalarLinkage")
}
fn main() -> io::Result<()> {
    let dir = std::env::args_os().nth(1).expect("output class directory");
    emit(
        Path::new(&dir)
            .join("org/broadinstitute/hellbender/utils/smithwaterman")
            .as_path(),
    )
}
