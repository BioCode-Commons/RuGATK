//! Exceptions on the Rust side of the boundary.
//!
//! [`Thrown`] is what ported code propagates with `?` wherever the upstream Java throws:
//! - [`Thrown::Java`]: an exception token from the JVM. It holds the class, `getMessage()`,
//!   `toString()`, the superclass chain, the cause chain and a handle on the retained
//!   `Throwable`, so it can be raised, inspected, wrapped and printed exactly as stock would.
//! - [`Thrown::Rust`]: an exception a ported GATK class throws (for example a
//!   `UserException`). Its message is composed in Rust from exact strings; printing it
//!   materialises a stand-in `Throwable` in Java whose `toString()` is the same text.
//! - [`Thrown::Internal`]: a RuGATK failure (boundary bug, unsupported invocation). It is
//!   never caught by ported `catch` logic and ends the run with a distinct exit status.
//!
//! Token encoding (a nested `MSG` section or a whole EXCEPTION response; rows are throwables):
//!
//! | section | kind | content |
//! |---|---|---|
//! | 0 | STR | binary class name |
//! | 1 | STR | `getMessage()` (null allowed) |
//! | 2 | STR | `toString()` |
//! | 3 | I32 | row of the cause, or -1 |
//! | 4 | HANDLE | the retained `Throwable` |
//! | 5 | I32 | `rows + 1` offsets into section 6 |
//! | 6 | STR | superclass names, nearest first, ending with `java.lang.Throwable` |
//!
//! In an EXCEPTION response row 0 is the thrown exception. Other messages may hold several
//! roots in one table (for example one per failing cell) and refer to them by row.

use super::wire::{Handle, Msg, WireError};
use crate::java::lang::JStr::JStr;
use std::fmt;

/// A Java class as Rust-thrown exceptions name it: binary name and superclasses.
#[derive(Debug, PartialEq, Eq)]
pub struct JClass {
    /// Binary name, for example `org.broadinstitute.hellbender.exceptions.UserException$BadInput`.
    pub name: &'static str,
    /// Superclasses, nearest first, ending with `java.lang.Throwable`.
    pub supers: &'static [&'static str],
}

/// Well-known JDK throwable classes.
#[allow(non_upper_case_globals)]
pub mod jdk {
    use super::JClass;

    pub const THROWABLE: &str = "java.lang.Throwable";
    pub const EXCEPTION: &str = "java.lang.Exception";
    pub const ERROR: &str = "java.lang.Error";
    pub const RUNTIME_EXCEPTION: &str = "java.lang.RuntimeException";
    pub const OUT_OF_MEMORY_ERROR: &str = "java.lang.OutOfMemoryError";

    pub static RuntimeException: JClass = JClass {
        name: RUNTIME_EXCEPTION,
        supers: &[EXCEPTION, THROWABLE],
    };
    pub static IllegalArgumentException: JClass = JClass {
        name: "java.lang.IllegalArgumentException",
        supers: &[RUNTIME_EXCEPTION, EXCEPTION, THROWABLE],
    };
    pub static IllegalStateException: JClass = JClass {
        name: "java.lang.IllegalStateException",
        supers: &[RUNTIME_EXCEPTION, EXCEPTION, THROWABLE],
    };
    pub static NullPointerException: JClass = JClass {
        name: "java.lang.NullPointerException",
        supers: &[RUNTIME_EXCEPTION, EXCEPTION, THROWABLE],
    };
}

/// One throwable of a token's chain.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct JavaThrowable {
    pub class: JStr,
    /// Exactly `getMessage()`; `None` is null.
    pub message: Option<JStr>,
    /// Exactly `toString()`.
    pub to_string: JStr,
    /// Superclass names, nearest first.
    pub supers: Vec<JStr>,
    /// The retained `Throwable` (0 if the table did not retain it).
    pub handle: Handle,
    /// The object stands in for an exception thrown by ported Rust code: its Java stack
    /// frames are not the ones stock would print.
    pub stand_in: bool,
    pub cause: Option<Box<JavaThrowable>>,
}

impl JavaThrowable {
    pub fn is_instance_of(&self, class: &str) -> bool {
        self.class == class || self.supers.iter().any(|s| *s == class)
    }
}

/// An exception thrown by ported Rust code.
#[derive(Clone, Debug)]
pub struct RustThrowable {
    pub class: &'static JClass,
    /// Exactly what upstream `getMessage()` returns; `None` is null.
    pub message: Option<JStr>,
    pub cause: Option<Thrown>,
}

/// Why a run stops outside GATK's own error handling.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InternalKind {
    /// A boundary or RuGATK bug: exit [`crate::rugatk::launch::INTERNAL_ERROR`].
    Bug,
    /// A command, argument or path the native code does not support: strict mode fails with
    /// [`crate::rugatk::launch::UNSUPPORTED`] and never falls back.
    Unsupported,
}

#[derive(Clone, Debug)]
pub struct InternalError {
    pub kind: InternalKind,
    pub message: String,
}

/// Anything ported code can throw. See the module documentation.
#[derive(Clone, Debug)]
pub enum Thrown {
    Java(Box<JavaThrowable>),
    Rust(Box<RustThrowable>),
    Internal(Box<InternalError>),
}

/// Result of ported code that can throw.
pub type JResult<T> = Result<T, Thrown>;

impl Thrown {
    /// A new exception of a ported or JDK class.
    pub fn new(class: &'static JClass, message: impl Into<JStr>) -> Thrown {
        Thrown::Rust(Box::new(RustThrowable {
            class,
            message: Some(message.into()),
            cause: None,
        }))
    }

    pub fn with_cause(
        class: &'static JClass,
        message: Option<JStr>,
        cause: Option<Thrown>,
    ) -> Thrown {
        Thrown::Rust(Box::new(RustThrowable {
            class,
            message,
            cause,
        }))
    }

    pub fn bug(message: impl Into<String>) -> Thrown {
        Thrown::Internal(Box::new(InternalError {
            kind: InternalKind::Bug,
            message: message.into(),
        }))
    }

    pub fn unsupported(message: impl Into<String>) -> Thrown {
        Thrown::Internal(Box::new(InternalError {
            kind: InternalKind::Unsupported,
            message: message.into(),
        }))
    }

    pub fn is_internal(&self) -> bool {
        matches!(self, Thrown::Internal(_))
    }

    /// Binary class name (`getClass().getName()`).
    pub fn class_name(&self) -> JStr {
        match self {
            Thrown::Java(t) => t.class.clone(),
            Thrown::Rust(t) => JStr::from(t.class.name),
            Thrown::Internal(_) => JStr::from("org.biocodecommons.rugatk.InternalError"),
        }
    }

    /// Java `instanceof` against a class name (superclasses only; interfaces are not tracked).
    pub fn is_instance_of(&self, class: &str) -> bool {
        match self {
            Thrown::Java(t) => t.is_instance_of(class),
            Thrown::Rust(t) => t.class.name == class || t.class.supers.contains(&class),
            Thrown::Internal(_) => false,
        }
    }

    /// `getMessage()`.
    pub fn get_message(&self) -> Option<JStr> {
        match self {
            Thrown::Java(t) => t.message.clone(),
            Thrown::Rust(t) => t.message.clone(),
            Thrown::Internal(e) => Some(JStr::from(e.message.as_str())),
        }
    }

    /// `toString()`: the class name, then `": "` and the message when it is not null.
    pub fn to_java_string(&self) -> JStr {
        match self {
            Thrown::Java(t) => t.to_string.clone(),
            _ => {
                let mut s = self.class_name();
                if let Some(m) = self.get_message() {
                    s.push_str(": ");
                    s.push_jstr(&m);
                }
                s
            }
        }
    }

    /// Whether printing this exception's stack trace would show frames stock never prints:
    /// some link of the chain was thrown by ported Rust code (it has no Java frames, or a
    /// stand-in object's). Strict mode refuses to print such a trace.
    pub fn has_rust_frames(&self) -> bool {
        match self {
            Thrown::Java(t) => {
                let mut link = Some(&**t);
                while let Some(l) = link {
                    if l.stand_in {
                        return true;
                    }
                    link = l.cause.as_deref();
                }
                false
            }
            Thrown::Rust(_) | Thrown::Internal(_) => true,
        }
    }

    /// The JVM handle of a Java throwable, if any.
    pub fn handle(&self) -> Option<Handle> {
        match self {
            Thrown::Java(t) if !t.handle.is_null() => Some(t.handle),
            _ => None,
        }
    }
}

impl fmt::Display for Thrown {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Thrown::Internal(e) => write!(f, "RuGATK internal error: {}", e.message),
            _ => write!(f, "{}", self.to_java_string()),
        }
    }
}

impl From<WireError> for Thrown {
    fn from(e: WireError) -> Thrown {
        Thrown::bug(e.to_string())
    }
}

/// Decodes all rows of a token table.
pub fn decode_token_table(table: &Msg<'_>) -> Result<Vec<JavaThrowable>, WireError> {
    let class = table.strs(0)?;
    let message = table.strs(1)?;
    let text = table.strs(2)?;
    let cause = table.i32s(3)?;
    let handle = table.handles(4)?;
    let super_off = table.i32s(5)?;
    let supers = table.strs(6)?;
    let stand_in = table.bools(7)?;
    let n = class.len();
    if message.len() != n
        || text.len() != n
        || cause.len() != n
        || handle.len() != n
        || super_off.len() != n + 1
        || stand_in.len() != n
    {
        return Err(WireError("token table columns differ in length".into()));
    }
    // Build from the last row so that a cause (always a later row) exists first.
    let mut rows: Vec<Option<JavaThrowable>> = vec![None; n];
    for i in (0..n).rev() {
        let c = cause.get(i);
        let cause_row = if c < 0 {
            None
        } else {
            let c = c as usize;
            if c <= i || c >= n {
                return Err(WireError(format!("token row {i} has cause row {c}")));
            }
            Some(Box::new(rows[c].clone().ok_or_else(|| {
                WireError(format!("token row {c} decoded out of order"))
            })?))
        };
        let (a, b) = (super_off.get(i), super_off.get(i + 1));
        if a < 0 || b < a || b as usize > supers.len() {
            return Err(WireError(format!("token row {i} superclass range")));
        }
        rows[i] = Some(JavaThrowable {
            class: class
                .jstr(i)
                .ok_or_else(|| WireError("null token class".into()))?,
            message: message.jstr(i),
            to_string: text
                .jstr(i)
                .ok_or_else(|| WireError("null token toString".into()))?,
            supers: (a as usize..b as usize)
                .map(|k| supers.jstr(k).unwrap_or_default())
                .collect(),
            handle: handle.get(i),
            stand_in: stand_in.get(i),
            cause: cause_row,
        });
    }
    Ok(rows.into_iter().map(|r| r.expect("every row decoded")).collect())
}

/// Decodes row `root` of a token table into a [`Thrown`].
pub fn decode_token(table: &Msg<'_>, root: usize) -> Result<Thrown, WireError> {
    let mut rows = decode_token_table(table)?;
    if root >= rows.len() {
        return Err(WireError(format!("no token row {root}")));
    }
    Ok(Thrown::Java(Box::new(rows.swap_remove(root))))
}
