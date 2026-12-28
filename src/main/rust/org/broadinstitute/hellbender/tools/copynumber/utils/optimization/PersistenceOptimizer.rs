//! Local minima in decreasing order of topological persistence.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::contamination_math::double_cmp;
#[cfg(feature = "jvm-free")]
use crate::kernel_segmenter::double_cmp;

// Components are indices into a Vec, so this value can never be assigned.
const NO_COLOR: usize = usize::MAX;

struct Component {
    leftIndex: usize,
    rightIndex: usize,
    minIndex: usize,
    minValue: f64,
}

struct ExtremaPair {
    minIndex: usize,
    persistence: f64,
}
impl ExtremaPair {
    fn new(data: &[f64], a: usize, b: usize) -> Self {
        let (min, max) = if data[a] > data[b] {
            (b, a)
        } else if data[a] < data[b] || a < b {
            (a, b)
        } else {
            (b, a)
        };
        Self {
            minIndex: min,
            persistence: data[max] - data[min],
        }
    }
}

pub(crate) struct PersistenceOptimizer {
    minimaIndices: Vec<usize>,
    persistences: Vec<f64>,
}

impl PersistenceOptimizer {
    pub(crate) fn new(data: &[f64]) -> Result<Self, &'static str> {
        if data.is_empty() {
            return Err("Data must contain at least one element.");
        }
        let mut sortedIndices: Vec<_> = (0..data.len()).collect();
        sortedIndices.sort_by(|&a, &b| double_cmp(data[a], data[b]));
        let pairs = Self::findExtremaPairs(data, &sortedIndices);
        let minIndex = sortedIndices[0];
        let globalPersistence = data[sortedIndices[data.len() - 1]] - data[minIndex];
        drop(sortedIndices);
        let mut minimaIndices = Vec::with_capacity(pairs.len() + 1);
        let mut persistences = Vec::with_capacity(pairs.len() + 1);
        minimaIndices.push(minIndex);
        persistences.push(globalPersistence);
        for pair in pairs {
            minimaIndices.push(pair.minIndex);
            persistences.push(pair.persistence);
        }
        Ok(Self {
            minimaIndices,
            persistences,
        })
    }
    pub fn getMinimaIndices(&self) -> &[usize] {
        &self.minimaIndices
    }
    #[allow(dead_code)] // Available with getMinimaIndices on the upstream API.
    pub fn getPersistences(&self) -> &[f64] {
        &self.persistences
    }
    fn findExtremaPairs(data: &[f64], sortedIndices: &[usize]) -> Vec<ExtremaPair> {
        let mut components = Vec::<Component>::new();
        let mut colors = vec![NO_COLOR; data.len()];
        let mut pairs = Vec::new();
        for &i in sortedIndices {
            let left = if i == 0 { NO_COLOR } else { colors[i - 1] };
            let right = colors.get(i + 1).copied().unwrap_or(NO_COLOR);
            match (left, right) {
                (NO_COLOR, NO_COLOR) => {
                    colors[i] = components.len();
                    components.push(Component {
                        leftIndex: i,
                        rightIndex: i,
                        minIndex: i,
                        minValue: data[i],
                    });
                }
                (c, NO_COLOR) | (NO_COLOR, c) => {
                    let component = &mut components[c];
                    if i + 1 == component.leftIndex {
                        component.leftIndex = i;
                    } else if i.checked_sub(1) == Some(component.rightIndex) {
                        component.rightIndex = i;
                    }
                    colors[i] = c;
                }
                (l, r) => {
                    let a = components[l].minValue;
                    let b = components[r].minValue;
                    let dying = if b < a { l } else { r };
                    pairs.push(ExtremaPair::new(data, components[dying].minIndex, i));
                    let (keep, merge) = if a < b {
                        (l, r)
                    } else if a > b {
                        (r, l)
                    } else if l < r {
                        (l, r)
                    } else {
                        (r, l)
                    };
                    let from = components[merge].leftIndex;
                    let to = components[merge].rightIndex;
                    colors[from] = keep;
                    colors[to] = keep;
                    if components[keep].minIndex > components[merge].minIndex {
                        components[keep].leftIndex = from;
                    } else {
                        components[keep].rightIndex = to;
                    }
                    colors[i] = colors[i - 1];
                }
            }
        }
        drop(colors);
        drop(components);
        // Ties retain the encounter order of the watershed traversal.
        pairs.sort_by(|a, b| double_cmp(b.persistence, a.persistence));
        pairs
    }
}
