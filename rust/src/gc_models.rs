//! The GC models of one run, one for each population of its fragments: those that overlap a target
//! and those that do not. Extraction fits each on the fragments that lie in its population's
//! territory ([`Territory`]), and it weighs every fragment of the population.
//!
//! A population is named by whether it is on target. A whole genome has the other one only.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use anyhow::Result;
use log::info;
use pyo3::prelude::*;

use crate::blacklist::Blacklist;
use crate::gc_model::{fit, CellSet, FitConfig, FitError, GcGrid, GcKey, GcModel, Tally, DEFAULT_TRIM_K, SUPPORT_SHARE};
use crate::gc_reference::{off_target_territory, on_target_territory, ExpectedTable, ModelReference, Territory};
use crate::targets::Targets;

/// The key of a population in what Python is given.
fn key(on_target: bool) -> &'static str {
    if on_target { "on_target" } else { "off_target" }
}

/// What one population's model is fitted against.
struct Against {
    territory: Territory,
    /// Its expected counts, where they are saved for this territory and reference.
    saved: Option<ExpectedTable>,
}

/// What a run's models are fitted against. Made before the BAM is read, so that a file that cannot
/// be read stops the run there, and not after the whole pass.
pub struct Fitting {
    genome: String,
    reference: ModelReference,
    off_target: Against,
    /// `None` for a run without targets.
    on_target: Option<Against>,
}

/// The fragments of each population, as the lines of the fragment BED have them.
pub struct Counted {
    off_target: Population,
    on_target: Option<Population>,
}

struct Population {
    /// Those its model is fitted on.
    tally: Tally,
    /// Those of all its fragments that no model has a weight for: their GC count is not known, or
    /// their length is none of the model's.
    unplaced: u64,
}

impl Fitting {
    /// `genome` is the assembly's name, which the models carry. The off-target model leaves out the
    /// regions of `mask` beside the blacklist's, and takes its expected counts from the file `saved`
    /// if they are those of its territory.
    pub fn new(fasta: &Path, genome: &str, targets: Option<&Targets>, blacklist: Option<&Blacklist>,
               mask: Option<&Blacklist>, saved: Option<&Path>) -> Result<Self> {
        let reference = ModelReference::open(fasta)?;
        let left_out: Vec<&Blacklist> = blacklist.into_iter().chain(mask).collect();
        let territory = off_target_territory(reference.names(), targets, &left_out)?;
        let saved = match saved {
            Some(path) => ExpectedTable::saved_for(path, &reference, &territory, DEFAULT_TRIM_K)?,
            None => None,
        };
        let on_target = match targets {
            Some(targets) => Some(on_target_territory(reference.names(), targets, blacklist)?),
            None => None,
        };
        Ok(Self {
            genome: genome.to_string(),
            reference,
            off_target: Against { territory, saved },
            on_target: on_target.map(|territory| Against { territory, saved: None }),
        })
    }

    /// Whether the model of a fragment's population is fitted on it.
    pub fn takes(&self, on_target: bool, contig: &str, start: u64, end: u64) -> bool {
        let against = if on_target { self.on_target.as_ref() } else { Some(&self.off_target) };
        against.is_some_and(|against| against.territory.contains(contig, start, end))
    }

    /// No fragment counted yet, for [`Counted::add`].
    pub fn none_counted(&self) -> Counted {
        let population = |against: &Against| {
            let (min_len, max_len) = GcGrid::<u64>::lengths_for(DEFAULT_TRIM_K);
            let tally =
                Tally::new(min_len, max_len, DEFAULT_TRIM_K, self.reference.sha256(), &against.territory.digest());
            Population { tally: tally.expect("the model's own lengths have a key"), unplaced: 0 }
        };
        Counted { off_target: population(&self.off_target), on_target: self.on_target.as_ref().map(population) }
    }

    /// Fit each population's model on the fragments `counted` for it.
    pub fn fit(self, counted: Counted) -> Result<HashMap<&'static str, GcFit>> {
        let Self { genome, reference, off_target, on_target } = self;
        let mut fits = HashMap::from([(key(false), counted.off_target.fit(off_target, &reference, &genome)?)]);
        if let Some((population, against)) = counted.on_target.zip(on_target) {
            fits.insert(key(true), population.fit(against, &reference, &genome)?);
        }
        Ok(fits)
    }
}

impl Counted {
    /// Count a fragment of `length` bp and of GC count `gc`; `fitted` is whether its model is fitted
    /// on it ([`Fitting::takes`]).
    pub fn add(&mut self, on_target: bool, length: u64, gc: Option<u16>, fitted: bool) -> Result<()> {
        let population = if on_target { self.on_target.as_mut() } else { Some(&mut self.off_target) };
        let Some(Population { tally, unplaced }) = population else { return Ok(()) };
        let key = gc.and_then(|gc| Some(GcKey { length: u16::try_from(length).ok()?, gc }));
        *unplaced += u64::from(key.is_none_or(|key| tally.counts().index(key.length, key.gc).is_none()));
        match key {
            Some(key) if fitted => tally.add(key, 1).map(|_| ()),
            None if fitted => {
                tally.add_without_key(1);
                Ok(())
            }
            _ => Ok(()),
        }
    }
}

impl Population {
    fn fit(self, against: Against, reference: &ModelReference, genome: &str) -> Result<GcFit> {
        let (config, tally) = (FitConfig::default(), self.tally);
        let model = match (config.enough(tally.total()), against.saved) {
            (Err(too_few), _) => Err(too_few), // and no need to count what it is fitted against
            (Ok(()), saved) => {
                let expected = match saved {
                    Some(table) => table,
                    None => {
                        info!("Counting the windows the {} GC model is fitted against", against.territory.population());
                        let (min_len, max_len) = GcGrid::<u64>::lengths_for(DEFAULT_TRIM_K);
                        ExpectedTable::count(reference, genome, &against.territory, min_len, max_len, DEFAULT_TRIM_K)?
                    }
                };
                fit(&tally, &expected, &CellSet::from_expected(&expected, SUPPORT_SHARE)?, &config)
            }
        };
        let unweighted = if model.is_ok() { self.unplaced } else { 0 };
        Ok(GcFit { fit_fragments: tally.total(), unweighted, model: model.map_err(|e: FitError| e.to_string()) })
    }
}

/// The GC model of one population of a run, or why it has none.
#[pyclass(frozen)]
pub struct GcFit {
    model: std::result::Result<GcModel, String>,
    fit_fragments: u64,
    unweighted: u64,
}

impl GcFit {
    /// No model for a run whose reference cannot have one, for each population it has.
    pub fn none(why: &str, targets: bool) -> HashMap<&'static str, GcFit> {
        let populations = if targets { &[false, true][..] } else { &[false] };
        populations.iter()
            .map(|&on| (key(on), GcFit { model: Err(why.to_string()), fit_fragments: 0, unweighted: 0 }))
            .collect()
    }

    pub fn write_parquet(&self, path: &Path) -> Result<()> {
        match &self.model {
            Ok(model) => model.write_parquet(path),
            Err(why) => Err(anyhow::anyhow!("there is no GC model to write: {why}")),
        }
    }
}

#[pymethods]
impl GcFit {
    /// The model's compatibility hash ([`crate::gc_model::Provenance::digest`]); `None` without a model.
    #[getter]
    fn sha256(&self) -> Option<String> {
        self.model.as_ref().ok().map(|model| model.provenance().digest())
    }

    /// Why there is no model; `None` when there is one.
    #[getter]
    fn reason(&self) -> Option<&str> {
        self.model.as_ref().err().map(String::as_str)
    }

    /// How many fragments the model was fitted on, or there were to fit one on.
    #[getter]
    pub fn fit_fragments(&self) -> u64 {
        self.fit_fragments
    }

    /// How many of the population's fragments the model has no weight for: weighted values leave
    /// them out. 0 without a model, for then nothing is weighted.
    #[getter]
    pub fn unweighted_fragments(&self) -> u64 {
        self.unweighted
    }

    /// The share of the fitted fragments' weight that is held at the cap.
    #[getter]
    fn capped_share(&self) -> Option<f64> {
        self.model.as_ref().ok().map(|model| model.qc().capped_weight_share)
    }

    /// The share of the fitted fragments' weight that was taken from the nearest GC with a fit.
    #[getter]
    fn clamped_share(&self) -> Option<f64> {
        self.model.as_ref().ok().map(|model| model.qc().clamped_weight_share)
    }

    /// The share of the fitted fragments whose length borrowed from more of its neighbours.
    #[getter]
    fn widened_share(&self) -> Option<f64> {
        self.model.as_ref().ok().map(|model| model.qc().widened_fragment_share)
    }

    /// Write the model's file. An error without a model.
    fn write(&self, path: PathBuf) -> PyResult<()> {
        self.write_parquet(&path).map_err(|e| pyo3::exceptions::PyOSError::new_err(format!("{e:#}")))
    }
}
