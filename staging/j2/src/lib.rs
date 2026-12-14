//! Staging crate for RuGATK work package J2. Module paths mirror the future
//! `src/main/rust/java/...` tree of rugatk-core (`crate::java::util::HashMap` and so on), where
//! build.rs generates these declarations.

#![allow(non_snake_case)]

pub mod java {
    pub mod lang {
        pub mod Object;
        pub mod StrictMath;
    }
    pub mod util {
        pub mod Collections;
        pub mod HashMap;
        pub mod HashSet;
        pub mod LinkedHashMap;
        pub mod LinkedHashSet;
        pub mod Random;
        pub mod TreeMap;
    }
}
