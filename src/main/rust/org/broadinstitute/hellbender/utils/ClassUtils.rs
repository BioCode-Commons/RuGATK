//! ClassUtils over the linked classes supplied by a native plugin registry.
//! Discovery order and, for unordered Java sets, identity hashes are inputs.
#![allow(non_snake_case)]

use crate::failure::{DetailedFailure, Failure, HtsResult};
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::hash_set::HashSet as JavaSet,
};
use std::collections::HashSet;

#[derive(Default, Debug, Clone, Copy)]
pub struct Modifiers {
    pub primitive: bool,
    pub synthetic: bool,
    pub interface: bool,
    pub local: bool,
    pub private: bool,
    pub abstractClass: bool,
    pub hasPublicConstructor: bool,
}

/// The parent list includes inherited superclasses and superinterfaces.
/// Class identity uses the registry ID to distinguish separate class loaders.
pub struct Class<'a, T> {
    pub id: usize,
    pub name: &'a str,
    pub simpleName: &'a str,
    pub parents: &'a [usize],
    pub modifiers: Modifiers,
    pub identityHashCode: Option<i32>,
    /// A declared zero-argument constructor. Its error is the exception thrown
    /// by the constructor body, before reflection wraps it.
    pub constructor: Option<fn() -> HtsResult<T>>,
}

impl<T> Class<'_, T> {
    fn isAssignableFrom(&self, candidate: &Self) -> bool {
        self.id == candidate.id || candidate.parents.contains(&self.id)
    }

    fn inPackage(&self, package: &str) -> bool {
        package.is_empty() || self.name.strip_prefix(package).is_some_and(|s| s.starts_with('.'))
    }

    fn displayName(&self) -> String {
        if self.modifiers.primitive { return self.name.to_owned(); }
        let kind = if self.modifiers.interface { "interface" } else { "class" };
        format!("{kind} {}", self.name)
    }
}

pub fn canMakeInstances<T>(class: Option<&Class<'_, T>>) -> bool {
    let Some(class) = class else { return false; };
    let m = class.modifiers;
    !m.primitive && !m.synthetic && !m.interface && !m.local && !m.private &&
        !m.abstractClass && m.hasPublicConstructor
}

pub fn makeInstanceOf<T>(class: Option<&Class<'_, T>>) -> HtsResult<Option<T>> {
    let Some(class) = class.filter(|c| canMakeInstances(Some(*c))) else {
        return Ok(None);
    };
    // The public-constructor check and the no-argument constructor lookup
    // are distinct. A class with only a parameterized constructor fails here.
    let failed = |cause: String| {
        let message = format!(
            "org.broadinstitute.hellbender.exceptions.GATKException: Problem making an instance of {} Do check that the class has a non-arg constructor",
            class.displayName()
        );
        let detail = format!("{message}\nCaused by: {cause}");
        DetailedFailure(3, message, Some(detail))
    };
    let new = class.constructor.ok_or_else(|| {
        failed(format!("java.lang.NoSuchMethodException: {}.<init>()", class.name))
    })?;
    new().map(Some).map_err(|error| {
        let cause = error.2.unwrap_or(error.1);
        failed(format!("java.lang.reflect.InvocationTargetException\nCaused by: {cause}"))
    })
}

pub fn makeInstancesOfSubclasses<T>(
    class: &Class<'_, T>, package: &str, candidates: &[Class<'_, T>],
) -> HtsResult<Vec<T>> {
    // Barclay ClassFinder collects in LinkedHashSet order.
    let mut seen = HashSet::new();
    let mut result = Vec::new();
    for found in candidates {
        if found.inPackage(package) && class.isAssignableFrom(found) && seen.insert(found.id) {
            if let Some(instance) = makeInstanceOf(Some(found))? {
                result.push(instance);
            }
        }
    }
    Ok(result)
}

struct InterfaceKey {
    id: usize,
    position: usize,
    hash: i32,
}

impl JavaHash for InterfaceKey {
    fn java_hash(&self) -> i32 { self.hash }
}
impl JavaEq for InterfaceKey {
    fn java_equals(&self, other: &Self) -> bool { self.id == other.id }
}

pub fn knownSubInterfaces<'a, 's, T>(
    iface: &Class<'_, T>, candidates: &'a [Class<'s, T>],
) -> HtsResult<Vec<&'a Class<'s, T>>> {
    let package = iface.name.rsplit_once('.').map_or("", |(p, _)| p);
    let mut interfaces = JavaSet::new();
    let unsupported = |_| Failure(69, "ClassUtils requires Java tree-bin ordering".into());
    for (position, found) in candidates.iter().enumerate() {
        if found.id == iface.id || !found.modifiers.interface ||
            !found.inPackage(package) || !iface.isAssignableFrom(found)
        {
            continue;
        }
        let hash = found.identityHashCode.ok_or_else(||
            Failure(69, format!("No reference identity hash for {}", found.name)))?;
        interfaces.add(InterfaceKey { id: found.id, position, hash }).map_err(unsupported)?;
    }
    let order = interfaces.iter().map_err(unsupported)?;
    Ok(order.map(|key| &candidates[key.position]).collect())
}

pub fn knownSubInterfaceSimpleNames<'s, T>(
    iface: &Class<'_, T>, candidates: &[Class<'s, T>],
) -> HtsResult<Vec<&'s str>> {
    if !iface.modifiers.interface {
        return Err(Failure(3, format!(
            "java.lang.IllegalArgumentException: {} is not an interface", iface.displayName()
        )));
    }
    Ok(knownSubInterfaces(iface, candidates)?.into_iter().map(|c| c.simpleName).collect())
}

pub fn getClassesOfType<'a, 's, T>(
    target: &Class<'_, T>, classes: &'a [Class<'s, T>],
) -> Vec<&'a Class<'s, T>> {
    // Unlike discovery this list retains duplicates and the caller's order.
    classes.iter().filter(|class| target.isAssignableFrom(class)).collect()
}
