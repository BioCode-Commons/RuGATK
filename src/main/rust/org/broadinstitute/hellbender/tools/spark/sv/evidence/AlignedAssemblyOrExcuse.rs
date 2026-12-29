//! Decimal identifier formatting only. Minimum widths include the sign.
#![allow(non_snake_case)]

pub fn formatAssemblyID(assemblyId: i32) -> String {
    format!("asm{assemblyId:06}")
}

fn formatContigID(contigIdx: i32) -> String {
    format!("tig{contigIdx:05}")
}

pub fn formatContigName(assemblyId: i32, contigIdx: i32) -> String {
    format!("{}:{}", formatAssemblyID(assemblyId), formatContigID(contigIdx))
}
