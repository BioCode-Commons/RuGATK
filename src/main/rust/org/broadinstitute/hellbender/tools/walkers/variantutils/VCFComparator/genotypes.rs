//! Genotype and spanning deletion comparisons.
use super::*;

impl VCFComparator<'_> {
    pub(super) fn validateSingleSampleDeletions(
        &mut self,
        vc: &NamedVariant,
        matched: &NamedVariant,
        expected: &VariantContext,
        actual: &VariantContext,
        overlap: &[&NamedVariant],
        nearby: bool,
    ) -> HtsResult<()> {
        let eg = first(expected)?;
        let ag = first(actual)?;
        let ea = eg.getAlleles();
        let aa = ag.getAlleles();
        if self.ignoreGenotypePhasing && !actualHasNewAlleles(expected, actual)? {
            return Ok(());
        }
        let wrap = |e| wrapWithPosition(vc, e);
        if ea.first() != aa.first() || (ea.len() > 1 && aa.len() > 1 && ea[1] != aa[1]) {
            if eg.isPhased() && ea.get(1) == aa.first() && ea.first() == aa.get(1) {
                let pid = |g: &Genotype| {
                    g.getExtendedAttribute("PID")
                        .map(|v| v.to_string())
                        .unwrap_or_default()
                };
                return Err(wrap(user(format!("phasing is swapped. Actual in phaseset {} has {} expected in phaseset {} has {}",pid(ag),ag.getGenotypeStringWithReferenceState(false),pid(eg),eg.getGenotypeStringWithReferenceState(false)))));
            }
            if overlap.is_empty() {
                return Err(wrap(makeGenotypeExceptionFromDifference(
                    "called genotype alleles",
                    ag.getGenotypeStringWithReferenceState(false),
                    eg.getGenotypeStringWithReferenceState(false),
                )));
            }
            for v in overlap {
                if first(v)?.isHomRef() {
                    self.checkAttributes(vc, matched, true).map_err(|e| {
                        if e.0 == 2 {
                            wrap(user(format!(
                                "INFO attributes do not match at {}:{}",
                                vc.getContig(),
                                vc.getStart()
                            )))
                        } else {
                            e
                        }
                    })?;
                    return self.checkGenotypes(eg, ag, nearby).map_err(wrap);
                }
            }
            if overlap.iter().any(|v| v.source.as_ref() == "actual") {
                if !self.allowMissingStars {
                    return Err(wrap(user(format!("genotype alleles do not match at spanning deletion site. {} has {} and {} has {}",vc.source,eg.toString(),matched.source,ag.toString()))));
                }
            } else {
                // Trimming the upstream context can still raise validation errors.
                self.trimAlleles(overlap[0], true)?;
            }
        }
        Ok(())
    }

    pub(super) fn checkGenotypes(&self, a: &Genotype, e: &Genotype, nearby: bool) -> HtsResult<()> {
        if a.getSampleName() != e.getSampleName() {
            return Err(user("Sample names do not match"));
        }
        if self.ignoreGq0 && nearby {
            return Ok(());
        }
        let aa = a.getAlleles();
        let ea = e.getAlleles();
        if aa != ea
            && (aa.len() != ea.len()
                || aa.iter().any(|v| {
                    aa.iter().filter(|x| *x == v).count() != ea.iter().filter(|x| *x == v).count()
                }))
        {
            return Err(makeGenotypeExceptionFromDifference(
                "alleles",
                list(aa),
                list(ea),
            ));
        }
        if !self.ignoreGenotypePhasing {
            if aa != ea || a.isPhased() != e.isPhased() {
                let x = a.getGenotypeStringWithReferenceState(false);
                let y = e.getGenotypeStringWithReferenceState(false);
                if x != y {
                    return Err(makeGenotypeExceptionFromDifference("genotype string", x, y));
                }
            }
            if a.isPhased() != e.isPhased() {
                return Err(makeGenotypeExceptionFromDifference(
                    "phasing status",
                    a.isPhased(),
                    e.isPhased(),
                ));
            }
        }
        if self.ignoreHomRefAttributes && a.isHomRef() {
            return Ok(());
        }
        for (name, x, y) in [
            ("DP presence", a.hasDP(), e.hasDP()),
            ("AD presence", a.hasAD(), e.hasAD()),
            ("GQ presence", a.hasGQ(), e.hasGQ()),
        ] {
            if x != y {
                return Err(makeGenotypeExceptionFromDifference(name, x, y));
            }
        }
        if !a.isHomRef()
            && a.hasGQ()
            && a.getGQ().wrapping_sub(e.getGQ()).wrapping_abs() > self.likelihoodTolerance
            && (a.getGQ() < 99 || e.getGQ() < 99)
        {
            return Err(makeGenotypeExceptionFromDifference(
                "GQ value",
                a.getGQ(),
                e.getGQ(),
            ));
        }
        if self.ignoreGenotypeAnnotations || !a.hasDP() {
            return Ok(());
        }
        if a.getDP() != e.getDP() {
            if self.dpChange == 0 {
                return Err(makeGenotypeExceptionFromDifference(
                    "DP value",
                    a.getDP(),
                    e.getDP(),
                ));
            }
            if a.getDP().wrapping_sub(e.getDP()) > self.dpChange {
                return Err(user(format!("DP difference exceeds allowable tolerance of {}, actual has {} expected has {}",self.dpChange,a.getDP(),e.getDP())));
            }
            if let (Some(x), Some(y)) = (a.getAD(), e.getAD()) {
                if x != y {
                    for (i, v) in x.iter().take(x.len().saturating_sub(1)).enumerate() {
                        let w = y.get(i).ok_or_else(|| {
                            exception(
                                "java.lang.ArrayIndexOutOfBoundsException",
                                format!("Index {i} out of bounds for length {}", y.len()),
                            )
                        })?;
                        if v.wrapping_sub(*w) > self.dpChange {
                            // Java prints two opaque int[] identities here. Do not invent
                            // identities from Rust memory addresses.
                            return Err(user(format!("AD difference exceeds allowable tolerance of {}, actual has {} expected has {}",self.dpChange,list(x),list(y))));
                        }
                    }
                }
            }
        }
        if a.hasPL() != e.hasPL() {
            return Err(makeGenotypeExceptionFromDifference(
                "PL presence",
                a.hasPL(),
                e.hasPL(),
            ));
        }
        if let (Some(x), Some(y)) = (a.getPL(), e.getPL()) {
            if x.len() != y.len() {
                return Err(user(format!(
                    "PL lengths for genotype vary: actual is size {} and expected is {}",
                    x.len(),
                    y.len()
                )));
            }
            if x.iter()
                .zip(y.iter())
                .any(|(v, w)| v.wrapping_sub(*w).wrapping_abs() > self.likelihoodTolerance)
            {
                return Err(makeGenotypeExceptionFromDifference(
                    "PL value",
                    list(x),
                    list(y),
                ));
            }
        }
        Ok(())
    }
}
