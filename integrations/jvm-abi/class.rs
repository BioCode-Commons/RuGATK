//! JVM linkage for Rust callbacks. Emits only native declarations, constants,
//! and straight-line calls to superclass constructors or methods (JVMS §4).
use std::{collections::HashMap, fs, io, path::Path};

#[derive(Hash, PartialEq, Eq, Clone)]
enum Constant {
    Utf8(String),
    Class(u16),
    String(u16),
    Long(i64),
    Integer(i32),
    Field(u16, u16),
    NameAndType(u16, u16),
    Method(u16, u16),
    Handle(u8, u16),
    Dynamic(u16, u16),
}
fn u2(out: &mut Vec<u8>, value: u16) {
    out.extend(value.to_be_bytes());
}
fn u4(out: &mut Vec<u8>, value: u32) {
    out.extend(value.to_be_bytes());
}
pub struct Class {
    pool: Vec<u8>,
    constants: HashMap<Constant, u16>,
    next: u16,
    this: u16,
    parent: u16,
    interfaces: Vec<u16>,
    fields: Vec<Vec<u8>>,
    methods: Vec<Vec<u8>>,
    source_file: Option<(u16, u16)>,
    flags: u16,
    attributes: Vec<Vec<u8>>,
}
impl Class {
    fn add(&mut self, value: Constant) -> u16 {
        if let Some(index) = self.constants.get(&value) {
            return *index;
        }
        let index = self.next;
        match &value {
            Constant::Utf8(s) => {
                assert!(s.is_ascii());
                self.pool.push(1);
                u2(&mut self.pool, u16::try_from(s.len()).unwrap());
                self.pool.extend(s.as_bytes());
            }
            Constant::Class(n) => {
                self.pool.push(7);
                u2(&mut self.pool, *n);
            }
            Constant::String(n) => {
                self.pool.push(8);
                u2(&mut self.pool, *n);
            }
            Constant::Integer(n) => {
                self.pool.push(3);
                self.pool.extend(n.to_be_bytes());
            }
            Constant::Field(c, n) => {
                self.pool.push(9);
                u2(&mut self.pool, *c);
                u2(&mut self.pool, *n);
            }
            Constant::Long(n) => {
                self.pool.push(5);
                self.pool.extend(n.to_be_bytes());
                self.next += 1;
            }
            Constant::NameAndType(n, s) => {
                self.pool.push(12);
                u2(&mut self.pool, *n);
                u2(&mut self.pool, *s);
            }
            Constant::Handle(kind, index) => {
                self.pool.extend([15, *kind]);
                u2(&mut self.pool, *index);
            }
            Constant::Dynamic(bootstrap, name) => {
                self.pool.push(18);
                u2(&mut self.pool, *bootstrap);
                u2(&mut self.pool, *name);
            }
            Constant::Method(c, n) => {
                self.pool.push(10);
                u2(&mut self.pool, *c);
                u2(&mut self.pool, *n);
            }
        }
        self.next += 1;
        self.constants.insert(value, index);
        index
    }
    pub fn utf(&mut self, s: &str) -> u16 {
        self.add(Constant::Utf8(s.into()))
    }
    pub fn class(&mut self, s: &str) -> u16 {
        let i = self.utf(s);
        self.add(Constant::Class(i))
    }
    pub fn new(name: &str, parent: &str, interfaces: &[&str]) -> Self {
        let mut c = Self {
            pool: vec![],
            constants: HashMap::new(),
            next: 1,
            this: 0,
            parent: 0,
            interfaces: vec![],
            fields: vec![],
            methods: vec![],
            source_file: None,
            flags: 0x0021,
            attributes: Vec::new(),
        };
        c.this = c.class(name);
        c.parent = c.class(parent);
        for interface in interfaces {
            let i = c.class(interface);
            c.interfaces.push(i);
        }
        c
    }
    pub fn source_file(&mut self, name: &str) {
        self.source_file = Some((self.utf("SourceFile"), self.utf(name)));
    }
    fn head(&mut self, flags: u16, name: &str, sig: &str) -> Vec<u8> {
        let mut out = vec![];
        u2(&mut out, flags);
        u2(&mut out, self.utf(name));
        u2(&mut out, self.utf(sig));
        out
    }
    pub fn field(&mut self, flags: u16, name: &str, sig: &str, value: Option<u16>) {
        let mut f = self.head(flags, name, sig);
        if let Some(value) = value {
            u2(&mut f, 1);
            u2(&mut f, self.utf("ConstantValue"));
            u4(&mut f, 2);
            u2(&mut f, value);
        } else {
            u2(&mut f, 0);
        }
        self.fields.push(f);
    }
    pub fn serial_version(&mut self, n: i64) {
        let v = self.add(Constant::Long(n));
        self.field(0x001a, "serialVersionUID", "J", Some(v));
    }
    pub fn set_final(&mut self) {
        self.flags |= 0x0010;
    }
    pub fn constant_int(&mut self, name: &str, n: i32) {
        let value = self.add(Constant::Integer(n));
        self.field(0x0019, name, "I", Some(value));
    }
    pub fn field_ref(&mut self, owner: u16, name: &str, sig: &str) -> u16 {
        let name = self.utf(name);
        let sig = self.utf(sig);
        let pair = self.add(Constant::NameAndType(name, sig));
        self.add(Constant::Field(owner, pair))
    }
    pub fn static_enum(&mut self, name: &str, enum_class: &str, default: &str) {
        let sig = format!("L{enum_class};");
        self.field(0x0009, name, &sig, None);
        let enum_id = self.class(enum_class);
        let source = self.field_ref(enum_id, default, &sig);
        let dest = self.field_ref(self.this, name, &sig);
        let mut body = vec![0xb2];
        u2(&mut body, source);
        body.push(0xb3);
        u2(&mut body, dest);
        body.push(0xb1);
        self.code(8, "<clinit>", "()V", (1, 1), body, (None, &[]));
    }
    pub fn constant_string(&mut self, name: &str, s: &str) {
        let i = self.utf(s);
        let v = self.add(Constant::String(i));
        self.field(0x0019, name, "Ljava/lang/String;", Some(v));
    }
    pub fn private_field(&mut self, name: &str, sig: &str) {
        self.field(0x0002, name, sig, None);
    }
    /// Initialize one private final reference from the constructor's sole argument.
    pub fn reference_field_constructor(
        &mut self,
        name: &str,
        descriptor: &str,
        lines: &[(u16, u16)],
    ) {
        self.field(0x0012, name, descriptor, None);
        let mut body = vec![0x2a, 0xb7];
        u2(&mut body, self.reference(self.parent, "<init>", "()V"));
        body.extend([0x2a, 0x2b, 0xb5]);
        u2(&mut body, self.field_ref(self.this, name, descriptor));
        body.push(0xb1);
        self.code(
            1,
            "<init>",
            &format!("({descriptor})V"),
            (2, 2),
            body,
            (None, lines),
        );
    }
    pub fn generic_field(&mut self, name: &str, sig: &str, generic: &str) {
        let mut field = self.head(2, name, sig);
        u2(&mut field, 1);
        u2(&mut field, self.utf("Signature"));
        u4(&mut field, 2);
        u2(&mut field, self.utf(generic));
        self.fields.push(field);
    }
    pub fn native(&mut self, flags: u16, name: &str, sig: &str) {
        self.native_throws(flags, name, sig, &[]);
    }
    pub fn native_throws(&mut self, flags: u16, name: &str, sig: &str, exceptions: &[&str]) {
        let mut m = self.head(0x0100 | flags, name, sig);
        u2(&mut m, u16::from(!exceptions.is_empty()));
        if !exceptions.is_empty() {
            u2(&mut m, self.utf("Exceptions"));
            u4(&mut m, 2 + 2 * exceptions.len() as u32);
            u2(&mut m, exceptions.len() as u16);
            for exception in exceptions {
                u2(&mut m, self.class(exception));
            }
        }
        self.methods.push(m);
    }
    pub fn reference(&mut self, owner: u16, name: &str, sig: &str) -> u16 {
        let n = self.utf(name);
        let s = self.utf(sig);
        let pair = self.add(Constant::NameAndType(n, s));
        self.add(Constant::Method(owner, pair))
    }
    /// References only. Each instruction simply loads a parameter and invokes its target.
    pub fn constructor(
        &mut self,
        flags: u16,
        sig: &str,
        super_sig: &str,
        args: u8,
        after: Option<(&str, &str, &str)>,
    ) {
        let mut body: Vec<_> = (0..=args).map(|i| 0x2a + i).collect();
        body.push(0xb7);
        u2(&mut body, self.reference(self.parent, "<init>", super_sig));
        if let Some((owner, n, s)) = after {
            body.extend([0x2a, 0x2b, 0xb8]);
            let owner = self.class(owner);
            u2(&mut body, self.reference(owner, n, s));
        }
        body.push(0xb1);
        self.code(
            flags,
            "<init>",
            sig,
            ((args + 1).into(), (args + 1).into()),
            body,
            (None, &[]),
        );
    }
    pub fn callback(
        &mut self,
        flags: u16,
        method: (&str, &str),
        linkage: (&str, &str),
        slots: u8,
        ret: u8,
        generic: Option<&str>,
    ) {
        let (name, sig) = method;
        let (adapter, target) = linkage;
        let mut body: Vec<_> = (0..slots).map(|i| 0x2a + i).collect();
        body.push(0xb8);
        let owner = self.class(adapter);
        u2(&mut body, self.reference(owner, name, target));
        body.push(ret);
        self.code(
            flags,
            name,
            sig,
            (slots.into(), slots.into()),
            body,
            (generic, &[]),
        );
    }
    fn code(
        &mut self,
        flags: u16,
        name: &str,
        sig: &str,
        limits: (u16, u16),
        body: Vec<u8>,
        metadata: (Option<&str>, &[(u16, u16)]),
    ) {
        self.code_with_frames(flags, (name, sig), limits, body, metadata, &[]);
    }
    pub fn code_with_frames(
        &mut self,
        flags: u16,
        method: (&str, &str),
        limits: (u16, u16),
        body: Vec<u8>,
        metadata: (Option<&str>, &[(u16, u16)]),
        frames: &[u16],
    ) {
        let (name, sig) = method;
        let (generic, lines) = metadata;
        let mut stack_map = Vec::new();
        if !frames.is_empty() {
            u2(&mut stack_map, frames.len() as u16);
            let mut previous = -1i32;
            for &pc in frames {
                let delta = i32::from(pc) - previous - 1;
                assert!(delta >= 0);
                if delta < 64 {
                    stack_map.push(delta as u8);
                } else {
                    stack_map.push(251);
                    u2(&mut stack_map, delta as u16);
                }
                previous = i32::from(pc);
            }
        }
        let mut m = self.head(flags, name, sig);
        u2(&mut m, 1 + u16::from(generic.is_some()));
        u2(&mut m, self.utf("Code"));
        let line_bytes = if lines.is_empty() {
            0
        } else {
            8 + 4 * lines.len() as u32
        };
        u4(
            &mut m,
            12 + body.len() as u32
                + line_bytes
                + if frames.is_empty() {
                    0
                } else {
                    6 + stack_map.len() as u32
                },
        );
        u2(&mut m, limits.0);
        u2(&mut m, limits.1);
        u4(&mut m, body.len() as u32);
        m.extend(body);
        u2(&mut m, 0);
        u2(
            &mut m,
            u16::from(!lines.is_empty()) + u16::from(!frames.is_empty()),
        );
        if !stack_map.is_empty() {
            u2(&mut m, self.utf("StackMapTable"));
            u4(&mut m, stack_map.len() as u32);
            m.extend(stack_map);
        }
        if !lines.is_empty() {
            u2(&mut m, self.utf("LineNumberTable"));
            u4(&mut m, 2 + 4 * lines.len() as u32);
            u2(&mut m, lines.len() as u16);
            for &(pc, line) in lines {
                u2(&mut m, pc);
                u2(&mut m, line);
            }
        }
        if let Some(signature) = generic {
            u2(&mut m, self.utf("Signature"));
            u4(&mut m, 2);
            u2(&mut m, self.utf(signature));
        }
        self.methods.push(m);
    }
    pub fn access_flags(&mut self, flags: u16) {
        self.flags = flags;
    }
    pub fn string(&mut self, s: &str) -> u16 {
        let name = self.utf(s);
        self.add(Constant::String(name))
    }
    pub fn method_handle(&mut self, kind: u8, index: u16) -> u16 {
        self.add(Constant::Handle(kind, index))
    }
    pub fn invokedynamic(&mut self, name: &str, signature: &str, bootstrap: u16) -> u16 {
        let n = self.utf(name);
        let s = self.utf(signature);
        let pair = self.add(Constant::NameAndType(n, s));
        self.add(Constant::Dynamic(bootstrap, pair))
    }
    pub fn attribute(&mut self, name: &str, words: &[u16]) {
        let mut attr = Vec::new();
        u2(&mut attr, self.utf(name));
        u4(&mut attr, (words.len() * 2) as u32);
        for &word in words {
            u2(&mut attr, word);
        }
        self.attributes.push(attr);
    }
    /// A straight-line method can declare different operand-stack and local-slot maxima.
    pub fn bytecode(
        &mut self,
        flags: u16,
        name: &str,
        sig: &str,
        limits: (u16, u16),
        body: Vec<u8>,
        lines: &[(u16, u16)],
    ) {
        self.code(flags, name, sig, limits, body, (None, lines));
    }
    pub fn parameters(&mut self, names: &[&str]) {
        let key = self.utf("MethodParameters");
        let ids: Vec<_> = names.iter().map(|n| self.utf(n)).collect();
        let m = self.methods.last_mut().unwrap();
        let n = u16::from_be_bytes([m[6], m[7]]) + 1;
        m[6..8].copy_from_slice(&n.to_be_bytes());
        u2(m, key);
        u4(m, 1 + 4 * names.len() as u32);
        m.push(names.len() as u8);
        for i in ids {
            u2(m, i);
            u2(m, 0);
        }
    }
    pub fn write(self, dir: &Path, name: &str) -> io::Result<()> {
        let mut f = vec![0xca, 0xfe, 0xba, 0xbe, 0, 0, 0, 61];
        u2(&mut f, self.next);
        f.extend(self.pool);
        u2(&mut f, self.flags);
        u2(&mut f, self.this);
        u2(&mut f, self.parent);
        u2(&mut f, self.interfaces.len() as u16);
        for v in self.interfaces {
            u2(&mut f, v);
        }
        for list in [self.fields, self.methods] {
            u2(&mut f, list.len() as u16);
            for v in list {
                f.extend(v);
            }
        }
        u2(
            &mut f,
            self.attributes.len() as u16 + u16::from(self.source_file.is_some()),
        );
        for attr in self.attributes {
            f.extend(attr);
        }
        if let Some((key, value)) = self.source_file {
            u2(&mut f, key);
            u4(&mut f, 2);
            u2(&mut f, value);
        }
        fs::write(dir.join(format!("{name}.class")), f)
    }
}
