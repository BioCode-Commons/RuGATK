//! InverseAllele retains the original HTSJDK allele so that of(of(a)) is a.
#![allow(non_snake_case)]
use crate::{instance_method::invoke, reference_types::HtsResult};
use jni::{
    objects::{GlobalRef, JByteArray, JObject},
    JNIEnv,
};

pub enum InverseAllele {
    Original(GlobalRef),
    Inverse {
        internal: GlobalRef,
        base: GlobalRef,
    },
}

impl InverseAllele {
    pub fn of(&self, env: &mut JNIEnv, refFlag: bool) -> HtsResult<Self> {
        match self {
            Self::Inverse { internal, .. } => Ok(Self::Original(internal.clone())),
            Self::Original(internal) => env.with_local_frame(4, |env| {
                let bases = invoke!(env, internal, "getBases", "()[B", &[])?.l()?;
                let base = env.new_object(
                    "htsjdk/variant/variantcontext/SimpleAllele",
                    "([BZ)V",
                    &[(&bases).into(), refFlag.into()],
                )?;
                Ok(Self::Inverse {
                    internal: internal.clone(),
                    base: env.new_global_ref(base)?,
                })
            }),
        }
    }

    /// For the genotyping permutation only: SimpleAllele stores the same
    /// display bases and reference flag. The inverse tag stays in Rust.
    pub fn allele(&self) -> &GlobalRef {
        match self {
            Self::Original(a) | Self::Inverse { base: a, .. } => a,
        }
    }

    pub fn getDisplayString<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(4, |env| {
            let name = invoke!(
                env,
                self.allele(),
                "getDisplayString",
                "()Ljava/lang/String;",
                &[]
            )?
            .l()?;
            if matches!(self, Self::Original(_)) {
                return Ok(name);
            }
            let prefix = env.new_string("~")?;
            Ok(env
                .call_method(
                    &prefix,
                    "concat",
                    "(Ljava/lang/String;)Ljava/lang/String;",
                    &[(&name).into()],
                )?
                .l()?)
        })
    }
    pub fn getBases<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JByteArray<'j>> {
        if let Self::Original(a) = self {
            return Ok(invoke!(env, a, "getBases", "()[B", &[])?.l()?.into());
        }
        let raw = self.getDisplayString(env)?;
        let name = env.auto_local(raw);
        Ok(env
            .call_method(&*name, "getBytes", "()[B", &[])?
            .l()?
            .into())
    }
    pub fn isSymbolic(&self, env: &mut JNIEnv) -> HtsResult<bool> {
        match self {
            Self::Original(a) => Ok(invoke!(env, a, "isSymbolic", "()Z", &[])?.z()?),
            Self::Inverse { .. } => Ok(true),
        }
    }
    pub fn equals(&self, env: &mut JNIEnv, other: &Self) -> HtsResult<bool> {
        let mut eq = |a: &GlobalRef, b: &GlobalRef| -> HtsResult<bool> {
            Ok(invoke!(
                env,
                a,
                "equals",
                "(Ljava/lang/Object;)Z",
                &[b.as_obj().into()]
            )?
            .z()?)
        };
        match (self, other) {
            (Self::Original(a), Self::Original(b)) => eq(a, b),
            (
                Self::Inverse {
                    base: a,
                    internal: x,
                },
                Self::Inverse {
                    base: b,
                    internal: y,
                },
            ) => Ok(eq(a, b)? && eq(x, y)?),
            _ => Ok(false),
        }
    }
    pub fn hashCode(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        let hash = invoke!(env, self.allele(), "hashCode", "()I", &[])?.i()?;
        match self {
            Self::Original(_) => Ok(hash),
            Self::Inverse { internal, .. } => Ok(hash
                .wrapping_mul(31)
                .wrapping_add(invoke!(env, internal, "hashCode", "()I", &[])?.i()?)),
        }
    }
}
