//! The GC models of one run, one for each population of its fragments: those that overlap a target
//! and those that do not. Extraction fits each on the fragments that lie in its population's
//! territory ([`Territory`]), and it weighs every fragment of the population ([`GcModels`]).
//!
//! A population is named by whether it is on target. A whole genome has the other one only.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{anyhow, Context, Result};
use log::info;
use pyo3::prelude::*;

use crate::bed::Fragment;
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
    /// Those of all its fragments that [`GcModels::weight`] has no weight for: their GC count is not
    /// known, or their length is none of the model's.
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
        let mut fits = HashMap::from([(key(false), counted.off_target.fit(false, off_target, &reference, &genome)?)]);
        if let Some((population, against)) = counted.on_target.zip(on_target) {
            fits.insert(key(true), population.fit(true, against, &reference, &genome)?);
        }
        Ok(fits)
    }
}

impl Counted {
    /// Count a fragment of `length` bp and of GC count `gc`; `fitted` is whether its model is fitted
    /// on it ([`Fitting::takes`]), and `captured` whether it is on a captured repeat.
    pub fn add(&mut self, on_target: bool, length: u64, gc: Option<u16>, captured: bool, fitted: bool) -> Result<()> {
        let population = if on_target { self.on_target.as_mut() } else { Some(&mut self.off_target) };
        let Some(Population { tally, unplaced }) = population else { return Ok(()) };
        let key = gc.and_then(|gc| Some(GcKey { length: u16::try_from(length).ok()?, gc }));
        *unplaced += u64::from(
            !counts_as_one(captured, on_target) && key.is_none_or(|key| tally.counts().index(key.length, key.gc).is_none()),
        );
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
    fn fit(self, on_target: bool, against: Against, reference: &ModelReference, genome: &str) -> Result<GcFit> {
        let (config, tally) = (FitConfig::of_population(on_target), self.tally);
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
            Err(why) => Err(anyhow!("there is no GC model to write: {why}")),
        }
    }
}

#[pymethods]
impl GcFit {
    /// What the model is known by ([`identity`]); `None` without a model.
    #[getter]
    fn identity(&self) -> Option<Identity> {
        self.model.as_ref().ok().map(identity)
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

/// Whether a fragment counts as 1 beside a model. Off target on a captured repeat it does: that model
/// is fitted on other DNA, and says nothing of what the probes pull in. On target that is what the
/// model is fitted on.
fn counts_as_one(captured: bool, on_target: bool) -> bool {
    captured && !on_target
}

/// The GC models a run's features weigh its fragments by: the files extraction wrote beside the BED.
///
/// A population without a model runs uncorrected. The other population's never stands in for it: its
/// GC bias is not theirs.
#[derive(Clone, Default)]
pub struct GcModels {
    off_target: Option<Arc<GcModel>>,
    on_target: Option<Arc<GcModel>>,
}

impl GcModels {
    /// Each population's model from its file, or none. A file that holds no model for the BED's GC
    /// counts is an error that names its population.
    pub fn load(off_target: Option<&Path>, on_target: Option<&Path>) -> Result<Self> {
        let load = |path: Option<&Path>, population: &str| {
            path.map(|path| read_model(path).map(Arc::new).with_context(|| format!("cannot load the {population} GC model")))
                .transpose()
        };
        Ok(Self { off_target: load(off_target, "off-target")?, on_target: load(on_target, "on-target")? })
    }

    /// The weight of a fragment by its own population's model: 1 where that population has none, and
    /// off target on a captured repeat. `None` for a fragment its model has no weight for: its GC
    /// count is not known, or its length is none of the model's. No weighted value takes it in.
    pub fn weight(&self, fragment: &Fragment, on_target: bool) -> Option<f64> {
        match if on_target { &self.on_target } else { &self.off_target } {
            Some(model) if !counts_as_one(fragment.captured, on_target) => {
                model.weight(u16::try_from(fragment.length).ok()?, fragment.gc_count)
            }
            _ => Some(1.0),
        }
    }

    /// Whether neither population has a model: then no fragment's GC is needed.
    pub fn is_empty(&self) -> bool {
        self.off_target.is_none() && self.on_target.is_none()
    }
}

/// The model in the file `path`, for the GC counts of a fragment BED.
fn read_model(path: &Path) -> Result<GcModel> {
    let model = GcModel::load_parquet(path)?;
    let trim = model.provenance().trim_k;
    if trim != DEFAULT_TRIM_K {
        return Err(anyhow!("{} counts GC without the outer {trim} bases of each end, and the BED without \
                            the outer {DEFAULT_TRIM_K}", crate::bed::shown(path)));
    }
    Ok(model)
}

type Identity = HashMap<&'static str, String>;

/// What a model is known by: `sha256`, its compatibility hash
/// ([`crate::gc_model::Provenance::digest`]), and the two parts of that hash that name what it was
/// fitted against. Two models that differ in the hash alone were fitted in different ways.
fn identity(model: &GcModel) -> Identity {
    let provenance = model.provenance();
    HashMap::from([
        ("sha256", provenance.digest()),
        ("reference_sha256", provenance.reference_sha256.clone()),
        ("territory_sha256", provenance.territory_sha256.clone()),
    ])
}

/// What the GC model in the file `path` is known by ([`identity`]). An error when no feature could
/// weigh by it.
#[pyfunction]
pub fn gc_model_identity(path: PathBuf) -> PyResult<Identity> {
    read_model(&path)
        .map(|model| identity(&model))
        .map_err(|e| pyo3::exceptions::PyValueError::new_err(format!("{e:#}")))
}
