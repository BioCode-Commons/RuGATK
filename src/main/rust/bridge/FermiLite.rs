//! Memory ownership boundary for the pinned, in-memory FermiLite core.
use crate::sv_fastq_utils::FastqRead;
use crate::{
    failure::HtsResult,
    fermi_lite_assembly_handler::{invalid, Assembly, Connection, Contig},
};
use std::{ffi::c_void, ptr, slice, sync::Mutex};

#[repr(C)]
struct Read {
    bases: *const u8,
    qualities: *const u8,
    length: i32,
}
#[repr(C)]
struct Unitig {
    length: i32,
    support: i32,
    bases: *const u8,
    coverage: *const u8,
    counts: [i32; 2],
    edges: *const c_void,
}
unsafe extern "C" {
    fn rugatk_fml_assemble(
        input: *const Read,
        n: i32,
        pop: i32,
        out: *mut *mut Unitig,
        count: *mut i32,
    ) -> i32;
    fn rugatk_fml_link(edges: *const c_void, i: usize, fields: *mut i32);
    fn fml_utg_destroy(n: i32, out: *mut Unitig);
}
struct Batch {
    ptr: *mut Unitig,
    n: i32,
}
impl Drop for Batch {
    fn drop(&mut self) {
        if !self.ptr.is_null() {
            // SAFETY: unique owner of the array allocated by fml_assemble.
            unsafe { fml_utg_destroy(self.n, self.ptr) }
        }
    }
}

impl Batch {
    fn graph(&self) -> HtsResult<Assembly> {
        if self.n == 0 {
            return Ok(Assembly::default());
        }
        if self.n < 0 || self.ptr.is_null() {
            return Err(invalid("Invalid assembly count"));
        }
        // SAFETY: the core returns n contiguous unitigs owned by this batch.
        let rows = unsafe { slice::from_raw_parts(self.ptr, self.n as usize) };
        let mut contigs = Vec::with_capacity(rows.len());
        for row in rows {
            let [a, b] = row.counts;
            if row.length <= 0
                || row.bases.is_null()
                || row.coverage.is_null()
                || a < 0
                || b < 0
                || ((a != 0 || b != 0) && row.edges.is_null())
            {
                return Err(invalid("Malformed FermiLite unitig"));
            }
            // SAFETY: both arrays have length bytes. Copy before the batch drops.
            let mut ctg = unsafe {
                Contig::new(
                    slice::from_raw_parts(row.bases, row.length as usize).to_vec(),
                    Some(slice::from_raw_parts(row.coverage, row.length as usize).to_vec()),
                    row.support,
                )
            };
            for i in 0..a as usize + b as usize {
                let mut fields = [0; 4];
                // SAFETY: there are a + b overlaps and the shim writes exactly four ints.
                unsafe { rugatk_fml_link(row.edges, i, fields.as_mut_ptr()) }
                let [target, overlap, rev, tr] = fields;
                ctg.connections.push(Connection {
                    target: target as usize,
                    overlap,
                    reverse: rev != 0,
                    target_reverse: tr != 0,
                });
            }
            contigs.push(ctg);
        }
        let out = Assembly { contigs };
        out.validate()?;
        Ok(out)
    }
}

#[allow(non_snake_case)]
pub fn createAssembly(reads: &[FastqRead], pop_variant_bubbles: bool) -> HtsResult<Assembly> {
    create_from_reads(reads, pop_variant_bubbles)
}
pub(crate) fn create_from_reads<R: std::borrow::Borrow<FastqRead>>(
    reads: &[R],
    pop_variant_bubbles: bool,
) -> HtsResult<Assembly> {
    if reads.is_empty() {
        return Ok(Assembly::default());
    }
    let n = i32::try_from(reads.len()).map_err(|_| invalid("Too many reads"))?;
    let mut input = Vec::with_capacity(reads.len());
    let mut total = 0i32;
    for item in reads {
        let read = item.borrow();
        let bases = read.getBases();
        let quals = read.getQuals();
        if bases.is_empty() || !bases.is_ascii() || bases.contains(&0) || bases.len() != quals.len()
        {
            return Err(invalid(
                "Expected nonempty ASCII bases with one quality per base",
            ));
        }
        let length = i32::try_from(bases.len()).map_err(|_| invalid("Read too long"))?;
        total = total
            .checked_add(length)
            .ok_or_else(|| invalid("Assembly exceeds native limits"))?;
        input.push(Read {
            bases: bases.as_ptr(),
            qualities: quals.as_ptr(),
            length,
        });
    }
    static LOCK: Mutex<()> = Mutex::new(());
    let _guard = LOCK
        .lock()
        .map_err(|_| invalid("FermiLite lock unavailable"))?;
    let mut batch = Batch {
        ptr: ptr::null_mut(),
        n: 0,
    };
    // SAFETY: every pointer is valid for length bytes and borrowed from reads.
    // The C shim gives the core its own mutable, terminated copies.
    let status = unsafe {
        rugatk_fml_assemble(
            input.as_ptr(),
            n,
            pop_variant_bubbles.into(),
            &mut batch.ptr,
            &mut batch.n,
        )
    };
    if status != 0 {
        return Err(invalid("Cannot allocate FermiLite input"));
    }
    batch.graph()
}
