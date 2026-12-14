//! `java.lang` value semantics (clean-room, Java SE 17).
//!
//! One module per Java class. Java overloads are spelled with a suffix that
//! names the parameter shape (for example `Integer::toString_radix`), and
//! functions keep their Java names so call sites stay traceable to upstream.
//! Operations that can throw in Java return `Result<_, JavaException>` with the
//! exception class and the exact `getMessage()` text. Operations outside the
//! clean-room scope (regex, non-ASCII case mapping, floating-point to text)
//! return [`NeedsJvm`] so the caller routes them to the JVM.

#![allow(non_snake_case)]

pub mod Byte;
pub mod Character;
mod CharacterData;
pub mod Double;
pub mod Float;
pub mod Integer;
pub mod JStr;
pub mod Long;
pub mod Math;
pub mod Short;
pub mod StringFormat;
pub mod Throwable;
pub mod jls;

pub use self::JStr::JStr as JString;
pub use self::Throwable::{JResult, JavaException, NeedsJvm};
