//! GVCFBlockCombiningIterator over a single ordered stream of variant records.
#![allow(non_snake_case)]

use crate::{
    failure::HtsResult,
    gvcf_block_combiner_native::{genotype, BlockCombiner, GVCFBlockCombiner, ReferenceBlock},
    push_pull_transformer_native::PushPullTransformer,
    push_to_pull_iterator_native::PushToPullIterator,
    queryname_sam::exception,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{GenotypeBuilder, VariantContext, VariantContextBuilder};

impl<B: ReferenceBlock> PushPullTransformer<VariantContext, ()> for BlockCombiner<B> {
    fn submit(&mut self, item: VariantContext, _: &mut ()) -> HtsResult<()> {
        BlockCombiner::submit(self, item)
    }
    fn hasFinalizedItems(&self) -> bool {
        BlockCombiner::hasFinalizedItems(self)
    }
    fn signalEndOfInput(&mut self) -> HtsResult<()> {
        BlockCombiner::signalEndOfInput(self)
    }
    fn consumeFinalizedItems(&mut self) -> Vec<VariantContext> {
        BlockCombiner::consumeFinalizedItems(self)
    }
}

/// The Java constructor accepts a heterogeneous List<Number>. Integral
/// values narrow to their low 32 bits. Floating-point values truncate.
#[derive(Clone, Copy)]
pub enum PartitionNumber {
    Integral(i64),
    Floating(f64),
}

impl PartitionNumber {
    fn intValue(self) -> i32 {
        match self {
            Self::Integral(x) => x as i32,
            Self::Floating(x) => x as i32,
        }
    }
}

pub struct GVCFBlockCombiningIterator<I: Iterator, Blocks = GVCFBlockCombiner> {
    inner: PushToPullIterator<VariantContext, I, Blocks, ()>,
}

impl<I: Iterator<Item = HtsResult<VariantContext>>> GVCFBlockCombiningIterator<I> {
    /// As in the original constructor, each genotype supplies its own
    /// ploidy. The public defaultPloidy argument is intentionally unused.
    pub fn new(variants: I, gqPartitions: &[i32], _defaultPloidy: i32) -> HtsResult<Self> {
        Self::fromPartitions(Some(variants), gqPartitions)
    }

    pub fn newChecked(
        variants: Option<I>,
        gqPartitions: Option<&[Option<PartitionNumber>]>,
        _defaultPloidy: i32,
    ) -> HtsResult<Self> {
        let numbers = gqPartitions.ok_or_else(|| {
            exception(
                "java.lang.IllegalArgumentException",
                "The collection is null: collection must not be null or empty.",
            )
        })?;
        let values: Vec<i32> = numbers.iter().map(|number| {
            number.map(PartitionNumber::intValue).ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "The list of GQ partitions contains a null integer",
                )
            })
        }).collect::<HtsResult<_>>()?;
        Self::fromPartitions(variants, &values)
    }

    fn fromPartitions(variants: Option<I>, partitions: &[i32]) -> HtsResult<Self> {
        // The super-constructor sees the input only after the combiner
        // has validated its partitions. This order controls the first error.
        let combiner = GVCFBlockCombiner::new(partitions, false)?;
        let inner = PushToPullIterator::newChecked(variants, Some(combiner), &mut ())?;
        Ok(Self { inner })
    }
}

/// The upstream block keeps a reference to the first PL array. Reusing
/// the input list therefore exposes subsequent minima on that record.
/// The owner is always an exclusive borrow of a previously consumed slot.
pub struct RetainedBlocks<'a> {
    combiner: GVCFBlockCombiner,
    owner: Option<&'a mut VariantContext>,
}

impl<'a> PushPullTransformer<VariantContext, (), &'a mut VariantContext> for RetainedBlocks<'a> {
    fn submit(&mut self, item: &'a mut VariantContext, _: &mut ()) -> HtsResult<()> {
        let owner = &mut self.owner;
        self.combiner.submitWithHomRef(item.clone(), |combiner, vc| {
            combiner.addHomRefSiteObserved(vc, |minima, first| {
                if first {
                    *owner = minima.map(|_| item);
                } else if let (Some(record), Some(pls)) = (owner.as_deref_mut(), minima) {
                    let g = genotype(record)?;
                    if g.getPL() != Some(pls) {
                        // Replace only this slot. Its original GQ stays unchanged.
                        let mut gb = GenotypeBuilder::fromGenotype(g);
                        gb.PLFromSlice(pls);
                        let mut builder = VariantContextBuilder::fromVariant(record);
                        builder.genotypeList([gb.into_genotype()]);
                        *record = builder.makeOwned().map_err(internal)?;
                    }
                }
                Ok(())
            })
        })
    }
    fn hasFinalizedItems(&self) -> bool {
        self.combiner.hasFinalizedItems()
    }
    fn signalEndOfInput(&mut self) -> HtsResult<()> {
        self.owner = None;
        self.combiner.signalEndOfInput()
    }
    fn consumeFinalizedItems(&mut self) -> Vec<VariantContext> {
        self.combiner.consumeFinalizedItems()
    }
}

pub struct MutableRecords<'a>(std::slice::IterMut<'a, VariantContext>);

impl<'a> Iterator for MutableRecords<'a> {
    type Item = HtsResult<&'a mut VariantContext>;

    fn next(&mut self) -> Option<Self::Item> {
        self.0.next().map(Ok)
    }
}

impl<'a> GVCFBlockCombiningIterator<MutableRecords<'a>, RetainedBlocks<'a>> {
    /// For callers retaining and reusing the original list. The regular
    /// owned stream needs neither a clone nor any write-back.
    pub fn fromMutableSlice(
        variants: &'a mut [VariantContext],
        gqPartitions: &[i32],
        _defaultPloidy: i32,
    ) -> HtsResult<Self> {
        let blocks = RetainedBlocks {
            combiner: GVCFBlockCombiner::new(gqPartitions, false)?,
            owner: None,
        };
        let inner = PushToPullIterator::new(MutableRecords(variants.iter_mut()), blocks, &mut ())?;
        Ok(Self { inner })
    }
}

impl<I, Input, Blocks> GVCFBlockCombiningIterator<I, Blocks>
where
    I: Iterator<Item = HtsResult<Input>>,
    Blocks: PushPullTransformer<VariantContext, (), Input>,
{
    pub fn iterator(&mut self) -> &mut Self {
        self
    }
    pub fn hasNext(&self) -> bool {
        self.inner.hasNext()
    }
    pub fn next(&mut self) -> HtsResult<VariantContext> {
        self.inner.next(&mut ())
    }
    pub fn remove(&mut self) -> HtsResult<()> {
        self.inner.remove()
    }
    pub fn forEachRemaining(
        &mut self,
        mut action: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        while self.hasNext() {
            action(self.next()?)?;
        }
        Ok(())
    }
}

impl<I, Input, Blocks> Iterator for GVCFBlockCombiningIterator<I, Blocks>
where
    I: Iterator<Item = HtsResult<Input>>,
    Blocks: PushPullTransformer<VariantContext, (), Input>,
{
    type Item = HtsResult<VariantContext>;

    fn next(&mut self) -> Option<Self::Item> {
        self.hasNext().then(|| GVCFBlockCombiningIterator::next(self))
    }
}
