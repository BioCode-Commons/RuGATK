//! VariantContextWriter delegation and GATK 4.7.0.0 ShardingVCFWriter.
#![allow(non_snake_case)]
use crate::{
    gatk_variant_context_utils, io_utils,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

use crate::java_stack_trace::{AtJavaSite, Site};

fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.variant.writers.ShardingVCFWriter",
        method,
        "ShardingVCFWriter.java",
        line,
    )
}

pub trait VariantContextWriter {
    fn writeHeader(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()>;
    fn setHeader(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()>;
    fn add(&mut self, env: &mut JNIEnv, variant: &JObject) -> HtsResult<()>;
    fn close(&mut self, env: &mut JNIEnv) -> HtsResult<()>;
    #[allow(dead_code)]
    fn checkError(&self, env: &mut JNIEnv) -> HtsResult<bool>;
}

impl VariantContextWriter for Box<dyn VariantContextWriter> {
    fn writeHeader(&mut self, e: &mut JNIEnv, h: &JObject) -> HtsResult<()> {
        (**self).writeHeader(e, h)
    }
    fn setHeader(&mut self, e: &mut JNIEnv, h: &JObject) -> HtsResult<()> {
        (**self).setHeader(e, h)
    }
    fn add(&mut self, e: &mut JNIEnv, v: &JObject) -> HtsResult<()> {
        (**self).add(e, v)
    }
    fn close(&mut self, e: &mut JNIEnv) -> HtsResult<()> {
        (**self).close(e)
    }
    fn checkError(&self, e: &mut JNIEnv) -> HtsResult<bool> {
        (**self).checkError(e)
    }
}

impl VariantContextWriter for GlobalRef {
    fn writeHeader(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        env.call_method(
            self.as_obj(),
            "writeHeader",
            "(Lhtsjdk/variant/vcf/VCFHeader;)V",
            &[header.into()],
        )?;
        Ok(())
    }
    fn setHeader(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        env.call_method(
            self.as_obj(),
            "setHeader",
            "(Lhtsjdk/variant/vcf/VCFHeader;)V",
            &[header.into()],
        )?;
        Ok(())
    }
    fn add(&mut self, env: &mut JNIEnv, variant: &JObject) -> HtsResult<()> {
        env.call_method(
            self.as_obj(),
            "add",
            "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
            &[variant.into()],
        )?;
        Ok(())
    }
    fn close(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        env.call_method(self.as_obj(), "close", "()V", &[])?;
        Ok(())
    }
    fn checkError(&self, env: &mut JNIEnv) -> HtsResult<bool> {
        Ok(env
            .call_method(self.as_obj(), "checkError", "()Z", &[])?
            .z()?)
    }
}

pub(crate) struct ShardingVCFWriter {
    writer: GlobalRef,
    header: Option<GlobalRef>,
    maxVariantsPerShard: i32,
    basePath: GlobalRef,
    dictionary: GlobalRef,
    createMD5: bool,
    options: Vec<&'static str>,
    shardIndex: i32,
    shardSize: i32,
    enableWriteHeader: Option<bool>,
}

impl ShardingVCFWriter {
    pub(crate) fn new(
        env: &mut JNIEnv,
        basePath: &JObject,
        maxVariantsPerShard: i32,
        dictionary: &JObject,
        createMD5: bool,
        options: Vec<&'static str>,
    ) -> HtsResult<Self> {
        crate::utils::nonNull(basePath)?;
        if maxVariantsPerShard <= 0 {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: maxVariantsPerShard must be positive".into(),
            ));
        }
        let extensions = env
            .get_static_field(
                "htsjdk/samtools/util/FileExtensions",
                "VCF_LIST",
                "Ljava/util/List;",
            )?
            .l()?;
        let base = io_utils::removeExtension(env, basePath, &extensions)?;
        let writer = Self::createNewWriter(env, &base, 0, dictionary, createMD5, &options)
            .at_pending(env, site("<init>", 68))?;
        Ok(Self {
            writer,
            header: None,
            maxVariantsPerShard,
            basePath: env.new_global_ref(base)?,
            dictionary: env.new_global_ref(dictionary)?,
            createMD5,
            options,
            shardIndex: 0,
            shardSize: 0,
            enableWriteHeader: None,
        })
    }

    fn createNewWriter(
        env: &mut JNIEnv,
        basePath: &JObject,
        index: i32,
        dictionary: &JObject,
        createMD5: bool,
        options: &[&str],
    ) -> HtsResult<GlobalRef> {
        let name = Self::getShardFilename(env, basePath, index)?;
        let strings = env.new_object_array(0, "java/lang/String", JObject::null())?;
        let path = env
            .call_static_method(
                "java/nio/file/Paths",
                "get",
                "(Ljava/lang/String;[Ljava/lang/String;)Ljava/nio/file/Path;",
                &[(&name).into(), (&strings).into()],
            )?
            .l()?;
        let writer =
            gatk_variant_context_utils::createVCFWriter(env, &path, dictionary, createMD5, options)
                .at_pending(env, site("createNewWriter", 103))?;
        Ok(env.new_global_ref(writer)?)
    }

    fn getShardFilename<'j>(
        env: &mut JNIEnv<'j>,
        basePath: &JObject,
        index: i32,
    ) -> HtsResult<JObject<'j>> {
        let args = env.new_object_array(4, "java/lang/Object", JObject::null())?;
        let prefix = env.new_string(".shard_")?;
        let number = env
            .call_static_method(
                "java/lang/Integer",
                "valueOf",
                "(I)Ljava/lang/Integer;",
                &[index.into()],
            )?
            .l()?;
        let suffix = env
            .get_static_field(
                "htsjdk/samtools/util/FileExtensions",
                "COMPRESSED_VCF",
                "Ljava/lang/String;",
            )?
            .l()?;
        for (i, arg) in [basePath, &prefix, &number, &suffix]
            .into_iter()
            .enumerate()
        {
            env.set_object_array_element(&args, i as i32, arg)?;
        }
        let pattern = env.new_string("%s%s%05d%s")?;
        Ok(env
            .call_static_method(
                "java/lang/String",
                "format",
                "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                &[(&pattern).into(), (&args).into()],
            )?
            .l()?)
    }

    fn createNextShard(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        self.writer
            .close(env)
            .at_pending(env, site("createNextShard", 75))?;
        self.shardIndex = self.shardIndex.wrapping_add(1);
        self.shardSize = 0;
        self.writer = Self::createNewWriter(
            env,
            self.basePath.as_obj(),
            self.shardIndex,
            self.dictionary.as_obj(),
            self.createMD5,
            &self.options,
        )
        .at_pending(env, site("createNextShard", 78))?;
        self.initializeShardHeader(env)
            .at_pending(env, site("createNextShard", 80))
    }

    fn initializeShardHeader(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        let header=self.header.as_ref().ok_or_else(|| Failure(3,"java.lang.IllegalArgumentException: Attempted to create new shard before header has been set".into()))?;
        match self.enableWriteHeader {
            Some(true) => self.writer.writeHeader(env, header.as_obj()),
            Some(false) => self.writer.setHeader(env, header.as_obj()),
            None => Ok(()),
        }
    }

    fn assignHeader(&mut self, env: &mut JNIEnv, header: &JObject, write: bool) -> HtsResult<()> {
        if self.header.is_some() {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Cannot redefine header".into(),
            ));
        }
        self.header = if header.is_null() {
            None
        } else {
            Some(env.new_global_ref(header)?)
        };
        self.enableWriteHeader = Some(write);
        if write {
            self.writer.writeHeader(env, header)
        } else {
            self.writer.setHeader(env, header)
        }
    }
}

impl VariantContextWriter for ShardingVCFWriter {
    fn writeHeader(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        self.assignHeader(env, header, true)
    }
    fn setHeader(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        self.assignHeader(env, header, false)
    }
    fn add(&mut self, env: &mut JNIEnv, variant: &JObject) -> HtsResult<()> {
        if self.shardSize.wrapping_add(1) > self.maxVariantsPerShard {
            self.createNextShard(env)
                .at_pending(env, site("add", 167))?;
        }
        self.writer
            .add(env, variant)
            .at_pending(env, site("add", 169))?;
        self.shardSize = self.shardSize.wrapping_add(1);
        Ok(())
    }
    fn close(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        self.writer.close(env).at_pending(env, site("close", 151))
    }
    fn checkError(&self, env: &mut JNIEnv) -> HtsResult<bool> {
        self.writer.checkError(env)
    }
}
