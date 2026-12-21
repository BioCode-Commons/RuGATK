//! Keep the extraction roots until JVM shutdown. The JDK owns the hook and
//! paths, so cleanup also works after the native worker detaches.
#![allow(non_snake_case)]
use crate::{bucket_utils::unreflect, reference_types::HtsResult};
use jni::{
    objects::{AutoLocal, JObject},
    JNIEnv,
};

fn proxy<'j>(env: &mut JNIEnv<'j>, interface: &str, target: &JObject) -> HtsResult<JObject<'j>> {
    let ty = env.find_class(interface)?;
    Ok(env
        .call_static_method(
            "java/lang/invoke/MethodHandleProxies",
            "asInterfaceInstance",
            "(Ljava/lang/Class;Ljava/lang/invoke/MethodHandle;)Ljava/lang/Object;",
            &[(&ty).into(), target.into()],
        )?
        .l()?)
}

fn bind<'j>(env: &mut JNIEnv<'j>, target: &JObject, receiver: &JObject) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_method(
            target,
            "bindTo",
            "(Ljava/lang/Object;)Ljava/lang/invoke/MethodHandle;",
            &[receiver.into()],
        )?
        .l()?)
}

#[derive(Default)]
pub(crate) struct DeleteRecursivelyOnExitPathHook<'j> {
    paths: Option<AutoLocal<'j, JObject<'j>>>,
}
impl<'j> DeleteRecursivelyOnExitPathHook<'j> {
    pub(crate) fn add(&mut self, env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<()> {
        let paths = match &self.paths {
            Some(p) => p,
            None => {
                let queue =
                    env.new_object("java/util/concurrent/ConcurrentLinkedDeque", "()V", &[])?;
                env.with_local_frame(64, |env| Self::register(env, &queue))?;
                self.paths.insert(env.auto_local(queue))
            }
        };
        // Each createTempDirectory returns a fresh, distinct path.
        env.call_method(
            &**paths,
            "addFirst",
            "(Ljava/lang/Object;)V",
            &[path.into()],
        )?;
        Ok(())
    }
    fn register(env: &mut JNIEnv, queue: &JObject) -> HtsResult<()> {
        let path = env.find_class("java/nio/file/Path")?;
        let delete = unreflect(
            env,
            "htsjdk/samtools/util/IOUtil",
            "recursiveDelete",
            &[path],
        )?;
        // One failed deletion must not prevent the remaining roots from being visited.
        let ex = env.find_class("java/lang/Exception")?;
        let void = env
            .get_static_field("java/lang/Void", "TYPE", "Ljava/lang/Class;")?
            .l()?;
        let ty = env
            .call_static_method(
                "java/lang/invoke/MethodType",
                "methodType",
                "(Ljava/lang/Class;Ljava/lang/Class;)Ljava/lang/invoke/MethodType;",
                &[(&void).into(), (&ex).into()],
            )?
            .l()?;
        let ignore = env
            .call_static_method(
                "java/lang/invoke/MethodHandles",
                "empty",
                "(Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/MethodHandle;",
                &[(&ty).into()],
            )?
            .l()?;
        let safe = env
            .call_static_method(
                "java/lang/invoke/MethodHandles",
                "catchException",
                concat!(
                    "(Ljava/lang/invoke/MethodHandle;Ljava/lang/Class;",
                    "Ljava/lang/invoke/MethodHandle;)Ljava/lang/invoke/MethodHandle;"
                ),
                &[(&delete).into(), (&ex).into(), (&ignore).into()],
            )?
            .l()?;
        let consumer = proxy(env, "java/util/function/Consumer", &safe)?;
        let arg = env.find_class("java/util/function/Consumer")?;
        let each = unreflect(env, "java/lang/Iterable", "forEach", &[arg])?;
        let each = bind(env, &each, queue)?;
        let target = bind(env, &each, &consumer)?;
        let run = proxy(env, "java/lang/Runnable", &target)?;
        let thread = env.new_object(
            "java/lang/Thread",
            "(Ljava/lang/Runnable;)V",
            &[(&run).into()],
        )?;
        let runtime = env
            .call_static_method(
                "java/lang/Runtime",
                "getRuntime",
                "()Ljava/lang/Runtime;",
                &[],
            )?
            .l()?;
        env.call_method(
            runtime,
            "addShutdownHook",
            "(Ljava/lang/Thread;)V",
            &[(&thread).into()],
        )?;
        Ok(())
    }
}
