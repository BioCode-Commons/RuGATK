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
    final_class: bool,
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
    fn utf(&mut self, s: &str) -> u16 {
        self.add(Constant::Utf8(s.into()))
    }
    fn class(&mut self, s: &str) -> u16 {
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
            final_class: false,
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
    fn field(&mut self, flags: u16, name: &str, sig: &str, value: Option<u16>) {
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
        self.final_class = true;
    }
    pub fn constant_int(&mut self, name: &str, n: i32) {
        let value = self.add(Constant::Integer(n));
        self.field(0x0019, name, "I", Some(value));
    }
    fn field_ref(&mut self, owner: u16, name: &str, sig: &str) -> u16 {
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
        self.code(8, "<clinit>", "()V", 1, body, None);
    }
    pub fn constant_string(&mut self, name: &str, s: &str) {
        let i = self.utf(s);
        let v = self.add(Constant::String(i));
        self.field(0x0019, name, "Ljava/lang/String;", Some(v));
    }
    pub fn private_field(&mut self, name: &str, sig: &str) {
        self.field(0x0002, name, sig, None);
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
        let mut m = self.head(0x0100 | flags, name, sig);
        u2(&mut m, 0);
        self.methods.push(m);
    }
    fn reference(&mut self, owner: u16, name: &str, sig: &str) -> u16 {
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
        self.code(flags, "<init>", sig, args + 1, body, None);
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
        self.code(flags, name, sig, slots, body, generic);
    }
    fn code(
        &mut self,
        flags: u16,
        name: &str,
        sig: &str,
        slots: u8,
        body: Vec<u8>,
        generic: Option<&str>,
    ) {
        let mut m = self.head(flags, name, sig);
        u2(&mut m, 1 + u16::from(generic.is_some()));
        u2(&mut m, self.utf("Code"));
        u4(&mut m, 12 + body.len() as u32);
        u2(&mut m, slots.into());
        u2(&mut m, slots.into());
        u4(&mut m, body.len() as u32);
        m.extend(body);
        u2(&mut m, 0);
        u2(&mut m, 0);
        if let Some(signature) = generic {
            u2(&mut m, self.utf("Signature"));
            u4(&mut m, 2);
            u2(&mut m, self.utf(signature));
        }
        self.methods.push(m);
    }
    pub fn write(self, dir: &Path, name: &str) -> io::Result<()> {
        let mut f = vec![0xca, 0xfe, 0xba, 0xbe, 0, 0, 0, 61];
        u2(&mut f, self.next);
        f.extend(self.pool);
        u2(&mut f, if self.final_class { 0x0031 } else { 0x0021 });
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
        u2(&mut f, u16::from(self.source_file.is_some()));
        if let Some((key, value)) = self.source_file {
            u2(&mut f, key);
            u4(&mut f, 2);
            u2(&mut f, value);
        }
        fs::write(dir.join(format!("{name}.class")), f)
    }
}
