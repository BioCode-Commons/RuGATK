//! The JNI transport (S0a).
//!
//! One static method, `long Boundary.call(int service, int op, long handle, ByteBuffer req,
//! ByteBuffer resp)`, over direct little-endian buffers that wrap Rust-owned memory. Each
//! call returns `status << 48 | length`: OK, an exception token, PROTOCOL (a boundary bug),
//! or TOO_SMALL with the size needed, after which the response buffer grows and service 0
//! op 0 (RESUME) fetches the response Java kept, without running the op again.
//!
//! The single native entry point, `Boundary.run()`, is called once by Boot.main on the main
//! thread. It hands a [`JniChannel`] to `rugatk_core::rugatk::launch::run`, which catches
//! panics; this function catches any that escape, so no unwinding crosses into the JVM.
//! Shared file: edited by the lead only.

use jni::JNIEnv;
use jni::objects::{GlobalRef, JClass, JStaticMethodID};
use jni::signature::{Primitive, ReturnType};
use jni::sys::{jlong, jvalue};
use rugatk_core::rugatk::boundary::channel::{
    Channel, ChannelError, RESUME, Status, TransportStats,
};
use rugatk_core::rugatk::launch;
use std::time::Instant;

/// Initial capacity of the request and response buffers.
const INITIAL: usize = 64 << 10;

/// A direct ByteBuffer over a Rust allocation, remade when the allocation moves.
struct Direct {
    ptr: usize,
    cap: usize,
    buffer: GlobalRef,
}

/// [`Channel`] over JNI. Lives for one `Boundary.run()` call on the thread that made it.
pub struct JniChannel {
    env: *mut jni::sys::JNIEnv,
    class: GlobalRef,
    call: JStaticMethodID,
    request: Vec<u8>,
    response: Vec<u8>,
    req_buf: Option<Direct>,
    resp_buf: Option<Direct>,
    stats: TransportStats,
}

fn err(context: &str, e: impl std::fmt::Display) -> ChannelError {
    ChannelError(format!("{context}: {e}"))
}

impl JniChannel {
    /// Prepares calls into `Boundary` (the class whose native method is running).
    pub fn new(env: &mut JNIEnv<'_>, class: &JClass<'_>) -> Result<JniChannel, ChannelError> {
        let call = env
            .get_static_method_id(
                class,
                "call",
                "(IIJLjava/nio/ByteBuffer;Ljava/nio/ByteBuffer;)J",
            )
            .map_err(|e| err("Boundary.call", e))?;
        let class = env
            .new_global_ref(class)
            .map_err(|e| err("global reference to Boundary", e))?;
        Ok(JniChannel {
            env: env.get_raw(),
            class,
            call,
            request: Vec::with_capacity(INITIAL),
            response: vec![0; INITIAL],
            req_buf: None,
            resp_buf: None,
            stats: TransportStats::default(),
        })
    }

    fn env(&self) -> Result<JNIEnv<'static>, ChannelError> {
        // SAFETY: the pointer came from the JNIEnv of the native call that owns this channel,
        // which is still running on this thread.
        unsafe { JNIEnv::from_raw(self.env) }.map_err(|e| err("JNIEnv", e))
    }

    /// The direct buffer over (ptr, cap), remade if the memory moved.
    fn direct(
        env: &mut JNIEnv<'_>,
        slot: &mut Option<Direct>,
        ptr: *mut u8,
        cap: usize,
    ) -> Result<jni::sys::jobject, ChannelError> {
        if let Some(d) = slot.as_ref()
            && d.ptr == ptr as usize
            && d.cap == cap
        {
            return Ok(d.buffer.as_obj().as_raw());
        }
        // SAFETY: the memory is owned by this channel's Vec and stays valid while the buffer
        // is used; the buffer is replaced before the Vec reallocates again.
        let local = unsafe { env.new_direct_byte_buffer(ptr, cap) }
            .map_err(|e| err("NewDirectByteBuffer", e))?;
        let global = env
            .new_global_ref(&local)
            .map_err(|e| err("global reference to a ByteBuffer", e))?;
        env.delete_local_ref(local)
            .map_err(|e| err("DeleteLocalRef", e))?;
        let raw = global.as_obj().as_raw();
        *slot = Some(Direct {
            ptr: ptr as usize,
            cap,
            buffer: global,
        });
        Ok(raw)
    }

    fn invoke(&mut self, service: u32, op: u32, handle: i64) -> Result<i64, ChannelError> {
        let mut env = self.env()?;
        if self.request.capacity() == 0 {
            self.request.reserve(INITIAL);
        }
        let req = Self::direct(
            &mut env,
            &mut self.req_buf,
            self.request.as_mut_ptr(),
            self.request.capacity(),
        )?;
        let resp = Self::direct(
            &mut env,
            &mut self.resp_buf,
            self.response.as_mut_ptr(),
            self.response.len(),
        )?;
        let args = [
            jvalue { i: service as i32 },
            jvalue { i: op as i32 },
            jvalue { j: handle },
            jvalue { l: req },
            jvalue { l: resp },
        ];
        // SAFETY: a borrowed view of the global reference to the Boundary class.
        let class = unsafe { JClass::from_raw(self.class.as_obj().as_raw()) };
        self.stats.transport_calls += 1;
        let t0 = Instant::now();
        // SAFETY: the method id belongs to `class` and the arguments match its signature.
        let r = unsafe {
            env.call_static_method_unchecked(
                &class,
                self.call,
                ReturnType::Primitive(Primitive::Long),
                &args,
            )
        };
        self.stats.nanos += t0.elapsed().as_nanos() as u64;
        if env.exception_check().unwrap_or(true) {
            let _ = env.exception_clear();
            return Err(ChannelError(
                "Boundary.call threw (it must report exceptions as tokens)".into(),
            ));
        }
        r.and_then(|v| v.j()).map_err(|e| err("Boundary.call", e))
    }
}

impl Channel for JniChannel {
    fn request(&mut self) -> &mut Vec<u8> {
        &mut self.request
    }

    fn send(
        &mut self,
        service: u32,
        op: u32,
        handle: i64,
    ) -> Result<(Status, &[u8]), ChannelError> {
        self.stats.request_bytes += self.request.len() as u64;
        let mut r = self.invoke(service, op, handle)?;
        loop {
            let (status, len) = Status::decode(r)?;
            if status != Status::TooSmall {
                if len > self.response.len() {
                    return Err(ChannelError(format!(
                        "response of {len} bytes in a {}-byte buffer",
                        self.response.len()
                    )));
                }
                self.stats.response_bytes += len as u64;
                return Ok((status, &self.response[..len]));
            }
            let want = len.max(2 * self.response.len());
            self.response = vec![0; want];
            self.stats.resumes += 1;
            r = self.invoke(0, RESUME, 0)?;
        }
    }

    fn describe(&self) -> String {
        "jni".to_owned()
    }

    fn stats(&self) -> TransportStats {
        self.stats
    }
}

/// `static native long run()` of `org.biocodecommons.rugatk.boot.Boundary`.
#[unsafe(no_mangle)]
pub extern "system" fn Java_org_biocodecommons_rugatk_boot_Boundary_run(
    mut env: JNIEnv<'_>,
    class: JClass<'_>,
) -> jlong {
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        match JniChannel::new(&mut env, &class) {
            Ok(channel) => launch::run(Box::new(channel)),
            Err(e) => {
                eprintln!("RuGATK internal error: {e}");
                i64::from(launch::INTERNAL_ERROR)
            }
        }
    }));
    result.unwrap_or(i64::from(launch::INTERNAL_ERROR))
}
