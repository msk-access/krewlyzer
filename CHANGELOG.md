# Changelog

All notable changes to this project will be documented in this file.

## [Unreleased]

### Added

- **`--fragment-export` on `extract` and `run-all`: a file with a row for each fragment (#92).**
  `{sample}.fragments.parquet` has one row for each line of the BED, in its order, and 50 columns
  with what the fragment's two reads say of it: how they joined, their spans, indels, MAPQ, base
  quality, `NM` and `AS`; the soft- and hard-clipped bases at each end; the first 8 bases of each
  read, and how many differ from the reference; the raw reads of each strand behind a consensus read
  (Marianas and fgbio); and the bases on target and the distance to the nearest one. The BED keeps
  none of this, and nothing else does once the BAM has been read. It is written in the pass that
  writes the BED, always as Parquet, and is moved in with the rest of an extraction or not at all.
  Off by default: without the flag no other output changes. No feature reads it, and it is as
  sensitive as the BAM. The pipeline's parameter is `--fragment_export`, for both modes. Every
  extraction's record gains `fragment_export_status` and `fragment_export_error`.
  `validate-output` holds the file to its declared columns, reading its first 100,000 rows.
- **CI checks a pull request's fault list.** `fault-list.yml` runs `scripts/check_fault_list.py` on
  every pull request into `develop`, and again when its description is edited. Where there are new
  test functions, Python or Rust, it fails when one is on no line of the list at the top of the
  description, or when a line names no test of a changed test file, or two. It is on trial for 20
  merged pull requests, against a baseline of a median of 10 new test functions per code pull
  request.
- **The extraction record says whose ends were restored, and where the motif letters come from.**
  `{sample}.metadata` gains `ends_restored`, the number of fragments placed as they were before
  Marianas trimmed their reads, and `end_motif_source`: `reads`, `reference`, `mixed` when the
  EndMotif tables hold letters of both, or `none` when they hold no motif. `validate-output`
  reports a sample where only some fragments were restored, or where the two disagree.
- **A GC model by exact fragment length and GC count (#92).** Every GC-corrected feature uses it (see
  Changed). `gc_model.rs` fits one weight per length and GC count, against every window of the
  regions the fragments were counted over (`gc_reference.rs`, `ExpectedTable`; off target, from 1,000
  bases past a target on, where capture is over), smoothed over
  neighbouring lengths and GC counts: over more of them where fewer than 2,512 fragments are behind
  a length. It covers 40-1,000 bp. A length keeps its total weight, or, where it borrows, the
  fragments behind it keep theirs. The factors it replaces did not: on one length bin with genome-shaped
  expected counts, a moderate GC bias (`exp(4 GC)`) raises the bin's total by 21% at 100,000
  fragments and 39% at 10,000,000. A fragment the model cannot place, one with an N in its trimmed
  window among them, has no weight. The factors ignored the N and went by the GC of
  the other bases, and a fragment without an entry in the table weighed 1.
  On a synthetic 600 kb reference, an injected bias is recovered within 5% in cells holding 99.2% of
  2,000,000 fragments; at a tenth of that depth, 97.9%, short of the 98% asked for, which a test
  pins. `docs/guides/gc-correction.md` describes the model.
  The data folder gains what it leaves out of its regions: for a whole genome, the places a
  100-base read cannot be placed in (hg19 and hg38, from UCSC's tracks); for XS1 and XS2, the
  off-target repeats their probes also capture (hg19), on chromosomes 1-22, X and Y, with the 375
  families they are of (`captured_families.txt`, `scripts/add_captured_repeats.py`). It also gains the counted windows of XS1,
  XS2 and whole genomes on hg19, so that a run need not count them.
- **Extraction fits that GC model for each population of fragments (#92).** With GC correction on it
  writes `{sample}.gc_model.parquet` and, for a panel, `{sample}.gc_model.ontarget.parquet`, fitted on
  the BED's own lines, and warns of a population without one, with the reason. The record gains, for
  each population, the model's hash or `none:<reason>`, how many fragments it was fitted on and has
  no weight for, and three shares that say where the fit is thin; and `gc_mask`, the list its
  regions leave out. Without a saved count of the model's windows (hg38, or targets krewlyzer does
  not ship) the run counts them, which takes minutes for a whole genome;
  `krewlyzer build-gc-reference` saves them.
- **Simulated BAMs with known answers, and extraction scored on them (#92).** Each of 31 fragments
  is one case extraction can get wrong (`tests/invariants/truth.py`): clips, indels, either mate
  missing or of low MAPQ, mates across a chunk boundary, end-motif mismatches, family tags, a
  target's edge, an insert of N only, a contig the FASTA lacks. Extraction places 29 of them
  correctly. It loses the two whose R1 is missing or of low MAPQ, because it writes a fragment from
  its R1 alone; the same fault in R2 loses no fragment. Both are pinned, so a fix has to say so.
- **A PON names the GC models its donors were corrected with, and scores only samples corrected with
  the same (#92, breaking).** build-pon stops when its donors' models differ, saying how many have
  each, and writes the ones they agree on into the PON (`gc_models`). A sample corrected with others
  was scored all the same, under `pon_applied=True`. run-all, the tools on the unified pipeline and
  `region-entropy` now refuse it before any table is scored, and say whether the models differ in
  the reference, in the regions they are fitted on, or in how they are fitted. For that the record
  gains `gc_reference_sha256`, `gc_territory_offtarget` and `gc_territory_ontarget`. A PON that
  names no models is refused before any work, by run-all and by `check-pon`, which is every PON
  built before this one: rebuild it, pass `--skip-pon`, or set `KREWLYZER_ALLOW_OLD_PON=1`.
- **build-pon admits only donors made by its own code, and the PON records the commit (#99).**
  A donor folder or a BED whose record names another commit, names none (a package built
  without one, or a source tree git could not name), says its code had uncommitted changes, or
  does not say (a
  record written before the commit was recorded, or whose `krewlyzer_dirty` is neither true nor
  false: unknown is not clean) is refused by name. build-pon itself stops
  before any work, by either route, unless its own code names a commit and has no uncommitted
  changes, and says how to install it so. The PON's metadata gains `krewlyzer_commit`, the
  build's own; `validate-pon` prints it, `stamp-pon` leaves it alone, and the release guide's
  Phase 2.8 diffs a release against it.
  The Docker image and the release wheels are built with `KREWLYZER_BUILD_COMMIT` set to the
  release commit and `KREWLYZER_BUILD_DIRTY` to `false`, as are the packages CI tests; the
  release workflow checks that the cp310 wheel and the pushed image report both. run-all reuses a donor's earlier BED, and the GC factor and motif tables made with it,
  only when its record names this run's commit and neither run had uncommitted changes:
  otherwise a rerun after a code change kept the earlier commit's tables under a record naming
  the new one, which build-pon admitted. Extracting again, run-all first removes, with the
  earlier record, the earlier run's tables made from the BED it replaces: a rerun stopped after
  extracting (a time limit, a preempted node) left every one of them, unchanged, under the new
  record naming the new commit. UXM's table reads the BAM, not the BED, so it stays only when
  that record names this run's code, and goes first, before the record. A record whose commit is empty, as a TSV reads it back,
  is told its code was not identified rather than that it predates the field. A single tool into a
  folder another commit made, or with uncommitted changes on one side only, is refused before any
  work: its tables would have stood under a record naming the other code, or, raising
  `pon_applied`, renamed the folder's code to its own. A BED tool given a BED from another
  folder is refused when the record beside it names other code than the folder's, or none: its
  tables, and the GC factor table beside it, would have stood under the folder's record. The
  wheel check now runs in a venv of its own: the old step's `pip install` put the
  wheel outside the uv venv, which has no pip, and then checked the earlier build. A BED donor's
  record is now read with the record's text columns as text, as every other record reader reads
  it: a TSV record's digit-only commit or blacklist digest read back as a number.
- **Every run records the commit it ran, and refuses an extension built from other sources
  (#99).** `{sample}.metadata` gains `krewlyzer_commit` and `krewlyzer_dirty`, written by run-all,
  the single tools and extraction (so a folder extracted from a BED has them): in a checkout,
  `git rev-parse HEAD` and whether a tracked file differs from it (only in a checkout of its own:
  a copy of the sources inside another repository names none, rather than that repository's
  commit); otherwise the commit and dirty flag the build recorded, empty when it was given none. The version named a release, which a
  build between two releases, or one with uncommitted edits, shares with code that computes
  something else. In a checkout, every command now first compares the extension's
  `rust_sources_sha256` with the checkout's, and refuses with the rebuild command
  (`maturin develop --release`) when they differ: after a change under `rust/src`, every run had
  used the previous binary and said nothing. An installed package is not checked; it has no
  sources beside it. The output contract declares both columns, not required.
- **The extension records which Rust sources it was built from (#99).** `_core.build_info()`
  returns `rust_sources_sha256`, a hash of `rust/src`, `rust/Cargo.toml` and `rust/Cargo.lock`
  computed by `rust/build.rs`, and `krewlyzer.identity.rust_sources_sha256` computes the same
  value from a checkout, so the two can be compared. It also returns `commit` and `dirty`, as a
  build is given them in `KREWLYZER_BUILD_COMMIT` and `KREWLYZER_BUILD_DIRTY`, and empty
  otherwise; a build given a commit stops unless the second is `true` or `false`, since by
  default every such build reported a clean tree nobody had looked at. The build script runs no `git`, so a commit that changes no Rust needs no rebuild.
  A file or folder under `rust/src` whose name starts with `.` (a Mac's `.DS_Store`, an editor's
  swap file) is not a source and is not hashed, nor is a link, there or as `Cargo.toml` or
  `Cargo.lock`, as in Python's hash; and a build given a `KREWLYZER_BUILD_COMMIT` that
  is not a full SHA stops, naming it: a short one would never equal the commit a checkout reads.
  New build dependency: `sha2`.
- **`validate-cohort --expect` names every expected sample that has no fingerprint.** The cohort
  check reads one fingerprint per sample whose output was checked, so a sample whose run did not
  finish was simply absent from it, and the cohort passed on the rest. `--expect`, read as
  `validate-output --expect` reads it (a samplesheet's `sample` column, or a list of ids), now
  reports each one as `EXPECTED.NO_FINGERPRINT` (ERROR), and a fingerprint for a sample not
  expected as `EXPECTED.UNEXPECTED_SAMPLE` (WARN). Two options are for a pipeline step that
  reports rather than gates: `--warnings-out FILE` writes the ERROR and WARN findings as a few
  capped lines of text, each naming a capped number of samples, for the pipeline to print, and
  `--exit-zero` exits 0 once the reports are written, with the verdict kept in the report's
  `exit_code`. The CLI reference and README now also document `validate-output --expect` and
  its `EXPECTED.*` findings, which they lacked. Both commands now trim each id as the pipeline
  trims a samplesheet value (Groovy's `trim()`: the characters at or below U+0020 and no others);
  Python's `strip()` took a trailing non-breaking space off an id the pipeline ran under, and
  reported the sample missing beside an unexpected one.
- **What each optional stage did is recorded in `{sample}.metadata`.** run-all carries on past a
  failed optional stage by design, so one stage cannot cost a sample its other features; the
  outcome was in the log only, and "not requested" (no `--variants`, no `--assay`) left the same
  absent table as "requested and failed". Each of `uxm`, `mfsd`, `region_mds`, `gene_fsc`,
  `panel_wps`, `tfbs`, `atac`, `mds_z`, `mds_z_ontarget` and `region_mds_z` (Region-MDS's PON
  z-scoring) now records `{stage}_status` -- `ran`, `not_requested`, `no_variants`, `unavailable`
  or `failed` -- and `{stage}_error`, the exception's class name only, never its message (messages
  carry input paths; sample directories are named for the patient). One writer,
  `output_provenance.record_stage_outcomes`: run-all reads the record its own format writes and
  writes its formats; a single tool updates only the copies in the format(s) it wrote its tables
  in (so a `--output-format tsv` rerun beside a Parquet run-all leaves `.metadata.parquet`, and
  the stale `.parquet` table beside it, as they were) and creates none. run-all writes every
  status on every run, except that a rerun reusing cached motif tables (same PON) leaves `mds_z*`
  as recorded. A single tool records only the stages whose outputs it rewrote, each as it ended --
  `not_requested` included, as `motif --skip-pon` does for `mds_z` in the `MDS` it rewrote without
  one; `uxm`, `mfsd`, `region-mds` and `region-entropy` record `ran` when rerun by hand at
  run-all's `--output-format`, which is how a stage that failed under run-all gets fixed, and
  `motif` its MDS z-scores. `extract` never clears them: it refuses a record they are in (see
  *Fixed*). The columns are in the output contract as optional strings.
- **CI lints the Nextflow pipeline.** A `nextflow-lint` job in `test.yml` runs
  `nextflow lint nextflow/` on Nextflow 26.04.6 (its download checked against the SHA-256 GitHub
  records for it) and Java 21, and fails on any error, each annotated on its line up to GitHub's
  limit per step.
  Warnings do not fail it: develop has 143, all style. It reports a process called with more or
  fewer arguments than it declares inputs ("Incorrect number of call arguments, expected 1 but
  received 2"); until now CI had no Nextflow, so the pipeline reached it only as text. It does not
  see an input a module declares and never uses, a channel of the wrong tuple shape or a misspelt
  flag on a command line: each passed it with no error (`.agents/rules/validation-gates.md`).
  `test_every_nextflow_the_docs_name_is_at_the_floor_or_later` now holds the job's `NXF_VER` at the
  pipeline's floor or later, and the test docstrings that said CI has no Nextflow now say its test
  jobs have none.

### Removed

- **The GC factor tables and all that read them (#92, breaking).** `{sample}.correction_factors.*` and
  its `.ontarget` copy are no longer written, and with them go `mfsd --correction-factors`,
  `--correction-factors-ontarget` and `-F`, `validate --gc-factors`, the `gc_factors` section of
  `features.json`, the record's `gc_correction_computed` and `gc_factors_*`, and the data folder's
  `ref_genome_GC_*.parquet` and `valid_regions_*.bed.gz`. The GC models take their place (see Changed).
  Tables an earlier version left in a folder stay there, and nothing reads them.
- **GC code nothing called.** `gc_correction::correct_gc_bias` and `correct_gc_bias_wps`, a LOESS
  correction per region, with their tests, and `gc_reference::GcCorrectionFactors`, a factor table
  nothing built or read, with `get_length_bin_index`, which only it called. No output changes.
- **`--bait-padding` (`wps`, `run-all`), Nextflow's `--bait_padding` and `--asset_dir`, and the
  `capture_mask` column (breaking).** The mask marked the bins inside a bait and away from its
  edges, and nothing scored by it; WPS now says which bins its fragments can reach instead (see
  Changed). `--asset_dir` was read only for an assay's own WPS anchors, which no longer exist.
  Each option is refused as unknown: by the command line with exit 2, and by Nextflow 26.04 at
  launch. Take `--asset_dir` and `--bait_padding` out of launch commands. With them go
  `AssetManager.get_wps_anchors` and `krewlyzer._core.wps.calculate_wps`, a per-base writer no
  command called.

- **`build-gc-reference`'s panel mode.** With `--target-regions` it wrote
  `ref_genome_GC_{genome}.ontarget.parquet`: the expected counts over the 100 kb genome bins that
  touch a target, whose GC is the genome's, not the targets'. Nothing read it. The on-target GC
  model is now fitted at extraction against the fragments its targets could yield, so the panel
  mode is gone with its two outputs and `_core.gc.generate_valid_regions_ontarget`. The genome's
  GC reference is unchanged, and `-T` has another meaning (see Changed).

- **`krewlyzer.pon.calculate_on_target_rate`.** No command called it. It was a sixth reader of
  the targets file, with its own rule (a fragment on-target by its midpoint). With it go
  `ValidationResult.on_target_rate`, which nothing set, and the `on_target_rate` key the JSON
  output docs showed in `metadata`, which `features.json` never held.

- **`krewlyzer._core.fsd.calculate_fsd`.** No command called it: FSD runs in the single pass. It
  read the targets file with a loader of its own.

- **`krewlyzer extract --chromosomes`.** It was parsed and the result discarded, so
  `--chromosomes chr1` wrote a whole-genome BED, and a sample whose record looked complete. It is
  now refused as an unknown option (exit 2) rather than ignored. Passing it through was not an
  option: nothing recorded the subset, and a one-chromosome sample under a completion marker is
  indistinguishable from a whole one downstream. The docs advised it for memory errors; they now
  advise `--threads`.
- **`input_kind` `outputs` (#110).** `--from-outputs` recorded its cohort as `outputs`, which said
  read from BAMs while it refused a donor without motif tables, which only a BAM gives. It now
  takes a fragment BED's folder too, so a PON records instead what its donors' records say, by
  either route: `bam`, `bed` (a donor whose motifs were `unavailable`) or `mixed`. The gate still
  reads `outputs`, in a PON built before, as read from BAMs.
- **`krewlyzer run-all --chromosomes` and `krewlyzer motif --chromosomes`.** Both were parsed
  and never read, so `--chromosomes chr1` processed the whole genome, and `run-all` wrote that
  whole-genome sample under a `{sample}.metadata.parquet` that looked complete. They are now
  refused as unknown options (exit 2), before anything is written, rather than ignored. Passing
  the value through was not an option: nothing records a chromosome subset, and a
  one-chromosome sample under a completion marker is indistinguishable from a whole one
  downstream. The `motif` docs listed the option; they no longer do
  (`tests/invariants/test_no_ignored_options.py`).
- **`krewlyzer region-entropy --gc-factors`.** It corrected with a table other than the one
  extraction wrote beside the BED, and the sample's record, which holds one choice per
  population, then recorded that table for features that never used it. It is now refused as an
  unknown option (exit 2), before anything is written. To correct with a table, keep extraction's
  table beside the BED, where every feature step looks; `--no-gc-correct` still runs uncorrected.
  Its short flag `-F` was also `--output-format`'s, and Click gave it to `--output-format`, so it
  never named a factor table and every run printed four warnings about it; `-F` is now only
  `--output-format` (`tests/cli/test_cli.py` refuses a flag two options share).
- **`statrs`, an unused Rust dependency, and the redundant `homepage` key.**
  Cargo warned about both on every build of `rust/`, and a build whose output
  is always two warnings long is a build nobody reads — the ubuntu-26.04
  libclang-21 break was found in that noise.

  `statrs = "0.17"` was declared under `# Numerical` and referenced nowhere:
  `grep -rn statrs rust/src/` returns nothing, so `cargo::unused_dependencies`
  flagged it. It contributed compile time and eleven transitive crates
  (`nalgebra`, `simba`, `rand`, `rand_distr`, `bytemuck`, `wide`, ...) to
  every build and nothing to the binary. `rust/Cargo.lock` loses all twelve.

  `package.homepage` duplicated `package.repository` verbatim, which
  `cargo::redundant_homepage` warns about. One thing did read it, which the
  obvious check misses: maturin copied it into the wheel's `Home-page`, so
  that field is now empty where it used to carry the repository URL. It is the
  *deprecated* metadata field, superseded by `Project-URL` — and
  `[project.urls]` in `pyproject.toml` still emits
  `Project-URL: Homepage, https://github.com/msk-access/krewlyzer`, which is
  what PyPI renders the Homepage link from. So the link survives; only the
  dead field goes blank. Nothing else read it: the crate is a pyo3
  `extension-module` cdylib never published to crates.io, mkdocs has its own
  `repo_url`, Nextflow its own `homePage`, and no test, script or workflow
  mentions either field. `package.repository` stays, and is what cargo says is
  sufficient.
- **The bundled XS1 and XS2 subsets of the TFBS, ATAC and WPS anchor regions.**
  `xs1`/`xs2.meta_clusters_hg19.bed.gz`, `.TCGA_ATAC_peak.hg19.bed.gz` and
  `.wps_anchors.bed.gz` were cut to the earlier targets, and a panel run now splits the
  genome-wide regions by its own targets, so nothing read them. A command that names one by path
  has to drop the option: `--wps-anchors` with a panel's own anchors is refused.
- **`scripts/validate_output.py` (#110).** It ran `krewlyzer validate-output` from a checkout
  through a Typer app of its own, which did not leave local variables out of a crash's
  traceback: under Typer before 0.23.0 a crash printed them, among them the results folder,
  whose path can hold a sample identifier. Nothing in the repository ran it. Use
  `krewlyzer validate-output`, or `python -m krewlyzer.cli validate-output` from a checkout,
  which needs the extension built from the checkout's current Rust sources; the script did not.
  A command that still runs the script gets exit 2 from Python, which validate-output's exit
  codes would read as structural, to be retried: point it at `krewlyzer validate-output`. The
  CLI's app is now the only one, and `tests/unit/test_cli_tracebacks.py` covers it.
### Changed

- **Every GC-corrected feature uses the GC model; the LOESS factors are gone (#92, breaking).** FSC, FSR,
  FSD, OCF, WPS, TFBS, ATAC, gene FSC and mFSD weight a fragment by its exact length and GC count, with
  the model of its own population (`gc_models.rs`, `GcModels::weight`). **Every GC-weighted value
  changes, and values from before and after cannot be compared: extract samples again.** What else
  changes:
  - A fragment without a weight (an unknown base among those counted, or a length outside 40-1,000 bp)
    is left out of GC-weighted values. It counted as 1. mFSD's raw counts still hold it, and the record
    says how many there were.
  - **XS1 and XS2: off target, a fragment on a repeat that the probes also capture counts as 1.** How
    many such fragments a sample holds follows the capture, which differs several-fold between samples,
    and the off-target model is fitted on other DNA. Most off-target fragments of these panels are on
    such repeats. `krewlyzer mfsd` finds the list by `--assay`, and warns without one.
  - A model needs 25,000 fragments for a whole genome or off target, and 100,000 on target. Below that
    the population has none.
  - Gene FSC of a whole genome is corrected, with the genome-wide model.
  - A population without a model is warned about once for each run, with the reason, by whichever
    command finds it. A model whose hash is not the one the sample's record names stops the run.
  - The record names the models (`gc_model_*`), and `gc_correction_applied_*` says whether the features
    were corrected with them. `build-pon` refuses a donor whose record names none.
  - `krewlyzer mfsd` takes `--gc-model` and `--gc-model-ontarget`, and `krewlyzer validate` takes
    `--gc-model`.
  - Entries of this section that speak of GC factor tables describe what the models replaced. Their
    rules hold for the models: only extraction fits one, beside its BED, and none outlives that BED.
- **The fragment BED has two more columns, and a fragment of unknown GC no longer has GC 0 (#92,
  breaking).** `captured_repeat` is 1 where the fragment shares a base with a repeat that the panel's
  probes also capture. `gc_count` is how many of the fragment's bases are G or C,
  without the outer 10 on each side: with the length, what the new GC model looks a fragment up by.
  It is `.` where the reference does not know one of those bases. The GC fraction beside it is `NA`
  where the reference knows none of the fragment's bases; it was 0, which nothing told from a
  measured 0. `mean_gc` in `fsc_counts` leaves such fragments out, and is empty for a bin without a
  known GC, where it was 0. **A BED of an earlier version is refused: extract the sample again.** A
  line that cannot be read is an error that names it. Such lines were skipped, or counted at GC 0,
  without a word. `{sample}.fragments.parquet` has both columns too.
- **`build-gc-reference` counts what the new GC model is fitted against (breaking).** It writes one
  file, `{genome}.{assay}.gc_expected.parquet`, in place of `valid_regions_{genome}.bed.gz` and
  `ref_genome_GC_{genome}.parquet`. `--genome`, `--assay` and `--target-regions` say which regions it is for; `--bin-size` and
  `--genome-name` are gone. It took the blacklist's genome from the FASTA's file name and went on
  without a blacklist when it found none; both are errors now.
- **XS1: the 3 bases that Marianas trims from each end of a fragment are put back (#92). Every XS1
  value that depends on a fragment's ends or length changes.** Marianas deletes 3 bases from both
  ends of each consensus read it writes, after it has removed the UMI. XS1 fragments were therefore
  written 6 bases too short, and their end motif was bases 4 to 7. Extraction now places a read whose
  name starts with `Marianas:`, and its fragment, 3 bases further out at both ends, as far as the
  contig goes. The length limits apply to the restored length. The motifs of those ends come from the
  reference, for the reads no longer hold the bases, so a variant there is not seen. The UMI is not
  used. BAMs of other callers give the same output as before. XS1 and XS2 motif tables still differ
  for other reasons and are not comparable. `region-mds` does the same. It took a reference and never
  opened it; it now refuses one that cannot be read, or that is not the assembly of the BAM. `mfsd`
  adds the 6 bases to the size of each such fragment, and still reads REF and ALT only from bases
  that are in the read.

  > **Output change (XS1).** Do not compare XS1 tables made before this with tables made after it, and
  > rebuild an XS1 PON before scoring against it: its donors' fragments are 6 bases shorter and their
  > motifs start 3 bases further in. No check refuses a PON for this.
- **The fragment BED is written while the BAM is read.** Every fragment of the sample was held until
  the last read was in, then sorted and written. A contig is now written as soon as its reads are
  in. The file is the same. On a generated BAM of 4.7 million fragments, on 8 threads, extraction
  took 4.8 s instead of 12.7 and at most 255 MB of memory instead of 411. A BED that cannot be
  written (a full disk) ends the run at once, with an error that names the file: it gave only the
  system's reason. A pass over the BAM that fails once it has begun the BED removes it, or its error
  says that it cannot.
- **Extraction joins both reads of a fragment, and logs how they compare.** Each read was used by
  itself, so nothing could tell a fragment whose second read is missing from one whose reads
  disagree. The two are now joined by name into one record as the BAM is read, and the log counts
  the pairs that agree on the fragment, those that do not, the fragments with no read 2 joined to
  them or one that the filters refuse, and those not written because that holds for their read 1.
  The rows, motifs and GC counts follow the same rules as before, and no output changes:
  `test_extraction_rules.py` compares them with those rules written a second time.
- **The blacklist is searched as the targets are.** Extraction compared the fragment of every read
  with every region of the blacklist, one after another. It now finds the regions near it with the
  sorted search the targets already used, which both share (`intervals.rs`). No output changes.
- **A data folder of another krewlyzer version is refused.** `KREWLYZER_DATA_DIR` names a clone
  that upgrading the package leaves as it was, and the runs went on with its earlier files: another
  release's targets, for one, with no message. The folder now holds a `DIGEST` of its data files,
  compared with the code's own before anything is read from it, and the refusal prints the command
  that clones this version's data into a folder of its own. Updating the clone in place is not safe:
  `git checkout` can keep an earlier file and still report success. The documented clone commands
  take the data of the installed release, in a folder named for it. A folder you put together
  yourself needs this version's `DIGEST` file. A command that looks up bundled data checks the
  folder first, even when given every input; the others still run. Ten commands let a wrong
  `KREWLYZER_DATA_DIR` end in a traceback (`motif`, `fsc`, `fsd`, `fsr`, `ocf`, `wps`,
  `region-entropy`, `build-pon`, `build-gc-reference` and `validate`), and the others each reported
  it their own way. One report now covers them all.
- **The bundled XS1 and XS2 targets are the capture probes.** `xs2.targets.bed.gz` held the
  regions the panel was designed to cover, so a fragment caught by the part of a probe that reaches
  past them counted as off-target. It now holds the 3,547 probes, 427,925 bases against 308,257:
  137,935 bases are new, and 18,267 that no probe covers are gone, 5 whole regions among them, so
  fragments there move from on-target to off-target. `xs1.targets.bed.gz` already held its 3,339
  probes. Every probe in both is padded by 1 base on each side, which gives XS1's 4 zero-length
  fingerprint probes a length. The probe lists are bundled beside them, and
  `scripts/build_targets.py` builds both files. They have 3 columns: the region names are gone, and
  nothing read them. On- and off-target tables change, most for XS2, and a PON built on the earlier
  targets is refused: build it again.
- **CI tests a branch whose bundled data is newer than the last release's.** CI takes
  `src/krewlyzer/data` from the pinned release image, so once a change to that data was merged, its
  check would have failed every later pull request until the next release. It now takes from the
  image only the files that are the same as this commit's (`scripts/restore_lfs_objects.py`), and
  downloads the others from LFS; a notice on the run names them and their size. A file removed
  since the release no longer comes back with the image's copy, where a test of code that still
  read it would have passed.
- **Every record gains `motif_status` and `motif_error` (#110).** The `motif` stage is the
  genome-wide motif tables (`EndMotif`, `EndMotif1mer`, `BreakPointMotif`, `MDS`): `ran` when they
  are written, `unavailable` for a `build-pon` donor given as a fragment BED, which has no reads to
  count motifs from, and `failed` for a `build-pon` donor whose motif tables could not be written.
  That donor was put into the motif baselines from memory while its kept folder lacked the
  tables; it is now left out of them, with the reason, and the tables the write left are removed. Such a donor's kept folder was refused by `--from-outputs` as
  missing `.EndMotif`, so a PON built with a BED donor could not be rebuilt from its folders; its
  record now says why the tables are absent, and the rebuild reads the folder. The record also
  names the build's assay, which the donor's features are made with, not its extraction's: a BED
  extracted without `--assay` was refused by the rebuild as made for none. A run-all rerun
  that reuses its cached motif tables keeps the status the run that wrote them recorded, as it
  does for `mds_z`. `validate-output`'s message for a failed stage no longer names run-all.
- **The command that rebuilds a PON from its kept cache rebuilds that PON (#110).** The
  `--from-outputs` command a build with `--keep-sample-outputs` prints left out `--cohort-label`, so
  the rebuild recorded none, and it judged the kept folders itself, by checks the build had not
  applied. It now carries `--cohort-label`, `--allow-failures` when the build left a donor out
  (an input that did not exist among them), and each part quoted for the shell, and counts the
  donors it rebuilds from against every donor the sample list gave; the rebuild refuses the
  folders the build refused, by the same function. A donor whose run raised once its folder was
  complete, as a worker does that dies handing back its result, was left out of the PON and
  built from by the rebuild; the build now builds from it too, with a WARNING naming the error.
  A parallel build judges such a donor once every worker has exited: a broken pool fails each
  donor's future before it stops the workers, so a folder judged at once could still be written.
  A build that stops on a donor prints it too, when every donor has a folder; when one has none,
  as after a sequential build stops at its first failure, the log names those donors and prints
  no command, since a rebuild would leave them out without saying so. Printed after a stop, the
  command writes beside the PON the build was to write, named for its donors
  (`pon.4-of-5-donors.parquet`), never over it: the stopped build wrote nothing there, and run as
  printed the command replaced the PON already there with one built from fewer donors than asked.
- **The Rust floor is 1.88 (was 1.87).** `sha2` 0.11, which `rust/build.rs` uses to hash the
  sources the extension is built from (#99), requires it; `rust/Cargo.toml` declared 1.87.
- **`AGENTS.md` has testing rules.** An existing test of the same behaviour gets a new row before a
  new test is added. A pull request's description starts with its fault list: one line for each
  kind of fault it guards against, naming the one test function that guards it, new or with a new
  row in its file. Any other case is a row in a table, and a new test on no line is retired.
  Tests cover public behaviour only, a failing test is fixed or replaced rather than joined by a
  second, and every PR summary lists the tests added, modified and deleted, with a line of
  justification for each new one. A test audit is due on request, or when a module's tests pass
  about 1.5 times its source in lines (a guide, not a limit); no test is deleted on unchanged
  coverage alone, only once mutation testing (`mutmut`, `cargo-mutants`) shows the kill rate
  does not drop.

- **The Nextflow pipeline requires Nextflow 26.04.0 or later** (it said 22.10.1; nothing below
  25.10 was tested). Its typed params (see *Fixed*) need 26.04's parser: 25.10's default
  parser refuses a command-line param as not declared, and its strict parser reads the types
  in `main.nf` but not in the modules, which would still read `--skip_pon false` as true.
  Nextflow 25.10 now stops at launch, before any task: its default parser says a param given
  "is not declared"; its strict parser that `isolated` is required or, given `--isolated` and
  `--preemptable`, that the version does not match. A site's `NXF_SYNTAX_PARSER=v1` stops 26.04 too
  (`docs/nextflow/index.md` gives each message and the remedy). `scripts/run_krewlyzer_iris.sh`
  sets no `NXF_VER`: it runs the Nextflow its `nf-env` environment runs -- the release it
  installs, or the `NXF_VER` set in it -- so the version is set in one place. The local Nextflow
  gate runs on 26.04.0, the floor, and on the release that environment runs.
- **On a Slurm cluster, run the pipeline on Nextflow 26.11.0-edge or later.** On 26.04 and
  26.10 a run never ends once Slurm refuses a task that is then ignored, as `-profile iris`
  does after three retries: the ignored task never closes its outputs, so every task after it
  waits (Nextflow bug nextflow-io/nextflow#7893, fixed in 26.11.0-edge). Reproduced with a
  submitter that refuses every job on 26.04.0, 26.04.4, 26.04.6 and 26.10.7, and on 26.10.7 with
  the pipeline under `-profile iris` on a cluster; 26.11.0-edge ends both. It then exits 0 with the
  refused sample's later tasks not run, so `docs/nextflow/index.md` (*On a Slurm cluster*) says
  how to find the refused tasks (`FAILED` rows with no Slurm job id in the execution trace) and
  the samples that produced nothing (`krewlyzer validate-output --expect samplesheet.csv`), how
  to see Slurm's reason, which neither log gives, and how to set `NXF_VER` in `nf-env`, since
  Bioconda has no edge release and, as of this entry, no stable release has the fix. The same
  Nextflow fix returns the `maxForks` slot each refused submission held, which before it could
  stop `FILTER_MAF` even when retries were accepted.
  The IRIS example and the troubleshooting page point there. No behaviour changes.
- **`nextflow_schema.json` states every boolean with the config's default.**
  `require_proper_pair` was `true` there and `false` in the pipeline, and `silent`,
  `strict_validation` and `compress_tsv` were missing; `--silent` is now documented too. The
  config holds every default, and `tests/unit/test_nextflow_booleans.py` holds the schema, the
  parameters page and the help text to it. `monochrome_logs`, which nothing read, is removed,
  so passing it stops the run; `partition`, which `run-all`'s queue reads, is declared. The
  docs and the run-all refusal of a row without a `bam` say `--use_runall false`, which now
  works on the command line, in place of a `-params-file`.
- **mFSD applies the run's proper-pair filter, as extraction does.** run-all ran mFSD without the
  filter whatever `--require-proper-pair` said, while extraction applied it, so on a standard BAM
  the two counted different reads for one sample (and the record's new
  `filters_require_proper_pair` would have described extraction alone). run-all now passes its
  setting to mFSD (`mfsd_stage(require_proper_pair=)`), for the main BAM and `--mfsd-bam` alike,
  and samples a `--mfsd-bam` as it samples the main BAM: a consensus BAM under the filter, which
  would count no fragment, is refused before any work, naming `--no-require-proper-pair`. mFSD
  reads the flag as extraction does: an unpaired read is no proper pair. `krewlyzer mfsd
  --require-proper-pair` is honoured and is now the default, as in run-all; `mfsd` compares it
  with the record's `filters_require_proper_pair`, and samples its BAM the same way. run-all,
  `extract`, `motif` and `mfsd` print that check's warning through one function
  (`bam_utils.refuse_filters_the_bam_cannot_pass`); `motif` gains the note the others printed when
  under half the sampled reads pass.

  > **Output change:** mFSD values change for a standard (proper-pair-flagged) BAM run with the
  > default `--require-proper-pair`: improperly paired reads no longer count. Runs with
  > `--no-require-proper-pair` -- every consensus and duplex run, and the Nextflow default -- are
  > unchanged. The Nextflow modules pass `--no-require-proper-pair` for
  > `--require_proper_pair false` and nothing for `true`, so a tool-level run with `true`, which
  > left mFSD unfiltered on every Nextflow version, now applies the filter to mFSD
  > (`tests/unit/test_nextflow_proper_pair.py` pins each tool's default against its module).
  > A standalone `mfsd` on a consensus BAM now needs `--no-require-proper-pair`, and a
  > `run-all --mfsd-bam` with a consensus BAM needs it too (the documented example gains it).
  > mFSD tables from earlier releases of a standard BAM run with the filter on count reads
  > extraction dropped: rerun mFSD for them.

- **FSC bin counts are written exactly.** `fsc_counts.tsv` rounded each count to 2 decimals. With
  GC correction on the counts are weighted, so every bin moved by up to 0.005, and a whole-genome
  FSC row adds 50 bins: its channels missed its own `total` by far more than float error, which
  `validate-output` reported. Rust now writes each count as the shortest decimal that reads back
  to the same float (`{:?}`, so a whole count keeps its `.0` and stays float64), and the reads
  that compute FSC and FSR, and the format conversion, go through `fsc_processor.read_fsc_counts`,
  which parses it exactly. Each bin's counts move by up to 0.005, so a row of n bins by up to
  n x 0.005 per channel: on a panel row holding a few fragments a channel can move about 0.5% and
  its `_log2` about 0.01. `FSC.gene` and `FSC.regions` are computed in Rust and do not move, and
  a PON built from older counts remains usable at that size of difference. `fsc_counts` is about
  1.9x larger as TSV and 1.7x as Parquet, and `features.json` about 2 MB larger for a
  whole-genome sample. Rerun FSC before validating results written before this. The docs called
  `fsc_counts` counts before GC correction, used to train the GC model; they are the GC-weighted
  counts FSC and FSR are computed from.

- **Only extraction fits a GC factor table; a feature step corrects with that table or runs
  uncorrected.** A feature step that found no off-target table beside its BED refitted one from the
  whole BED -- on-target fragments included in panel mode, so not the model extraction fits -- into
  its output folder, and corrected with it. It did so after run-all's or `build-pon`'s own
  extraction fitted none (a panel whose targets hold almost every fragment), while the record said
  none was computed; in every single tool and in Nextflow's tool-level mode; and in a rerun over a
  folder an earlier feature step had refitted into, which took that table for extraction's;
  `build-pon`'s GC gate accepted a donor corrected with it. The refit also numbered chromosomes
  once for the valid regions and again for the BED, so unless the BED met the valid regions'
  contigs in their order, with no contig only one of them holds ahead of the others, its fragments
  were checked against another chromosome's valid regions. The refit
  is removed (`run_unified_pipeline` no longer takes `gc_ref_path`, `valid_regions_path` or
  `correction_out_path`), and a table is looked for only beside the BED: one in the output folder
  may be another extraction's. With none, every feature that corrects with it runs uncorrected;
  run-all and the tools on the unified pipeline (`fsc`, `fsr`, `fsd`, `wps`, `ocf`) warn with each
  cause and its remedy, for the on-target table too: re-extract with GC correction, unless too few
  fragments left nothing to fit. Extraction records it (`gc_factors_offtarget=none:<reason>`,
  `gc_correction_applied_offtarget=False`); no single tool writes the GC choice, and one whose
  sample record names a table stops instead (next entry). A table beside the BED is not used either
  when extraction's record says it wrote none (`gc_correction_computed=False`): a feature step of an
  earlier build fitted it there, under extraction's name, and a rerun reusing the BED took it for
  extraction's. With no record beside the BED, the table there is used, whatever wrote it.
  `build-pon` refuses a donor whose extraction fitted no table, from a BAM or a BED, and stops; with
  `--allow-failures` it leaves the donor out. `build-pon --from-outputs` refuses a donor recorded as
  corrected with a table extraction did not write. `tests/invariants/test_factor_table_writes.py`
  pins these, and that the table extraction fitted changes the features.

  > **Output change:** where extraction fits no off-target table (a panel whose targets hold almost
  > every fragment), run-all, a single tool and Nextflow's tool-level mode now write uncorrected
  > GC-weighted features, where they used to correct them with a table refitted from the whole BED:
  > FSC, FSR, FSD, WPS, OCF and genome-wide TFBS and ATAC, and, where the on-target table is
  > missing too, panel WPS, TFBS and ATAC and run-all's mFSD, which fall back to the off-target
  > one. `build-pon`, from a BAM or a BED.gz, now stops on such a donor, or with `--allow-failures`
  > leaves it out. A single tool or tool-level mode given a BED with no extraction table beside it
  > does the same, and `region-entropy` no longer uses a table it finds in its output folder. A
  > folder an earlier build wrote into after extraction fitted no table can hold a refitted table
  > beside the BED, under extraction's name: run-all's folder, a single tool's with `-o` set to the
  > BED's own folder, or a `build-pon --keep-sample-outputs` cache. It is not used where
  > extraction's record says it wrote none. It is used where there is no record (a PON cache kept
  > by 0.9.2 or earlier),
  > or where a 0.9.x record says a table was computed when none was written. run-all and `extract`
  > refuse a 0.9.x folder, whose record does not list the read filters: re-extract into a fresh
  > folder, and do not give such a folder's BEDs to a single tool or `build-pon`.
- **A single tool whose GC tables differ from the sample's record exits 1 before writing.** `fsc`,
  `fsr`, `fsd`, `wps`, `ocf` and `region-entropy` compare the tables they would correct with
  against the ones extraction recorded, for the populations they correct only. A table found on
  one side only, or two kinds, stops the run with the remedy: rerun with the GC setting the record
  names, restore the table extraction wrote beside the BED, or use a fresh output folder. Two runs
  without a table agree, whatever the reasons. They used to run, and leave the sample's features
  corrected two ways under a record that names one.

  > **Output change:** an `extract` record gains `gc_factors_offtarget`, `gc_factors_ontarget`
  > and `gc_correction_applied_*`; run-all's are unchanged. A folder only `extract` wrote before
  > this release has none, and no later tool adds them: re-extract it before
  > `build-pon --from-outputs`.
- **`krewlyzer fsc` and `fsr` choose the window by mode, as run-all does.** Without
  `--continue-n`, a run with target regions now writes one 100 kb bin per row, and one without
  writes 50 (5 Mb). Both tools defaulted to 50 whatever the mode, so a panel sample's single-tool
  FSC/FSR held 1/50th of run-all's rows (on the synthetic sample, none). An explicit
  `--continue-n` is kept. The rule is one helper, `fsc_processor.default_continue_n`, that run-all
  calls too; its two numbers are in the claims registry.
- **`krewlyzer motif` excludes the genome's blacklist and takes run-all's read filters.** It
  passed no blacklist and fixed mapq 20, 65-1000 bp and duplicates skipped, so its tables counted
  fragments run-all's excluded (on the synthetic sample, MDS 0.960 against run-all's 0.927).
  It now takes `-x/--exclude-regions` (default: the bundled blacklist), `--mapq`, `--minlen`,
  `--maxlen` and `--skip-duplicates/--no-skip-duplicates`, with run-all's defaults. Motif tables
  from the single tool change accordingly; no PON is built from single-tool output. `extract`,
  run-all and `motif` resolve the blacklist through one function,
  `asset_resolution.resolve_exclude_regions`. Run-all passed the bundled path even where the
  file did not exist; that is now a warning, and the run keeps the fragments. `extract`'s
  fallback to a path that does not exist is removed.

- **A rerun into a sample's folder must use the settings recorded there.** A rerun with other
  settings writes another set of tables, and whatever the first run wrote that the second does not
  was left looking current: a panel folder rerun without its assay rewrote `TFBS` but not
  `TFBS.ontarget`, under one `tfbs=ran`, and `validate-output` could not tell (Greptile on #98).
  run-all, `extract` (which rewrites the record) and every feature tool that takes these settings
  now compare `genome` (`hg19` and `GRCh37` are one build), `assay`, the target regions (by file
  name, since Nextflow stages them anew in each task) and, where gene FSC is written, E1
  aggregation, against the record before writing anything, and refuse a difference with a message
  naming it. `fsc_e1_aggregation` is new in the record (run-all writes it), and `fsc` gains
  `--disable-e1-aggregation` so a run-all made with it can be repaired by `fsc`. `uxm` compares the
  genome only, which picks its marker file; `mfsd` takes none of these. `extract`, which rewrites
  the record from scratch, keeps the recorded E1 setting it does not decide, so a later run-all
  with the other one is still refused. Nextflow cannot be checked this way (each
  task starts in an empty folder); its docs now say to use a fresh `--outdir` per configuration.

- **A rerun into a sample's folder must also use the output format recorded there.** A rerun in
  another format rewrote its tables in that format and left the first run's beside them, and each
  reader then picked by its own rule: downstream, which reads only Parquet, the earlier run's
  Parquet; `resolve_table_path` (the PON build from outputs) the earlier run's TSV. Every CLI
  defaults to `--output-format tsv` and Nextflow writes Parquet, so a tool run by hand without
  `--output-format` into a Nextflow folder did this. The record gains `table_formats` (`.parquet`,
  `.tsv.gz`, `.parquet,.tsv`, ...), written by every writer of the record from its own
  `--output-format` and `--compress`; the configuration check compares it on every call, so every
  entry point refuses another format once the folder holds a record, and names the option to pass.
  `uxm`, `mfsd` and `motif` write no record, so one of them run alone in a fresh folder is not
  checked. `mfsd` now runs the check too (for the format, and its read filters below). A record from
  before this release is judged by its record files (one `.parquet` record is Parquet; a `.parquet`
  and a `.tsv` are `both`, though no refusal then advises `--output-format both`, since two runs
  look the same). A copy of the record in an extension the field does not name (a TSV run published
  over a Parquet one) makes the folder mixed, refused whatever the format. A hand rerun without
  `--output-format` into a Parquet folder that worked before is now refused: each one left stale
  Parquet. For Nextflow, where no task can see the published folder, `validate-output` reports a
  table in an extension outside `table_formats` as `FORMAT.MIXED` (error), and a pre-release record
  with tables in two extensions as `FORMAT.UNJUDGED` (skip).

- **Writers and readers of a sample's outputs take the format from the caller, with no default.**
  `write_motif_tables`, `record_stage_outcomes`, the `uxm`/`mfsd`/`region-mds` stage functions,
  the record helpers (`record_path`, `recorded_status`, `record_names_pon`, `record_pon_used`,
  `refuse_a_second_pon`, `stamp_metadata`), `load_requested_pon`, `run_features` and
  `process_sample` defaulted to `output_format="tsv"`, so a caller that left it out wrote -- or
  read -- TSV beside a Parquet run (invariant #6). `process_sample` did exactly that: its own
  `run_features` call passed no format (harmless only because the PON build passes TSV). They now
  require `output_format` and `compress` by keyword, so mypy reports a call without them.
  `process_fsd`, `apply_fsc_gene_pon`, `apply_fsc_region_pon` and `filter_fsc_to_e1` followed,
  since each now uses the format to choose the file it reads (see *Fixed*). A writer
  in that form needs no `scripts/check_output_format.py` rule; the rule in
  `.agents/rules/development.md` says so, and names the older processor writers that still default.

- **`validate-output` reads what each optional stage did.** A stage recorded `failed` is one
  `STAGE.FAILED` finding naming the stage and the exception's class, instead of an unexplained
  "absent" for each of its tables; ERROR when kreview reads one of those tables (Region-MDS,
  gene FSC, panel WPS, TFBS, ATAC, the MDS z-scores), WARN when it does not (UXM and mFSD, which
  `features.json` reads), which is the severity the absent tables had. A stage not requested gives
  no finding when kreview reads none of its tables -- no `--variants` was a WARN on every such run -- while a consumed
  table such as `MDS.gene` is still reported absent; making those conditional on `--assay` is its
  own change. A table present beside a stage that did not run in this run (`not_requested`,
  `no_variants`, `unavailable`) is `STAGE.UNEXPECTED_TABLE`: ERROR when kreview reads it,
  which it does as this run's, else WARN (`features.json` carries it either way).
  `mds_z` in `MDS` and `MDS.ontarget`, never declared, is now required where the record says it
  was computed (`ColumnRule.requires_stage`), and where a single tool rewrote the table without
  the PON (`not_requested`) in a sample still recorded as `pon_applied=True` -- downstream reads
  that sample as scored; the message says to rerun with the sample's PON. Not otherwise:
  requiring it whenever a PON was applied would be a false ERROR for a BED-built PON, which has
  no MDS baseline (`unavailable`). The same holds for `MDS.gene`'s `mds_z`/`mds_e1_z`. Being declared,
  it is also fingerprinted, so `validate-cohort` now checks it for degeneracy where present.

  Three cases newly fail under `--strict-validation` (off by default in Nextflow): a consumed
  table **present** beside a stage that failed in the same run (`STAGE.STALE_TABLE`: a previous
  run's table, or a partial one, that downstream would read as this run's) or beside a stage that
  did not run in it (`STAGE.UNEXPECTED_TABLE`: left by an earlier run in this directory), and a failed
  MDS z-score.
  One requirement is **loosened**: `MDS.gene`'s `mds_z` and `mds_e1_z` were required
  unconditionally, though they are written only with a PON that has a `region_mds` baseline, so
  every run without one was an ERROR. They are now required only where `region_mds_z_status` is
  `ran` -- which means **not at all for directories written before this release**. A directory
  without the status columns otherwise validates as before.

- **Reviews ask five standing questions, over the whole branch.** Every gate passed on #89, and so
  did our own reviews, each of one commit's diff; the automated PR review read the whole branch
  and found four real defects, all in its first commit. `.agents/rules/validation-gates.md` now
  says to review `merge-base..HEAD` rather than the newest commit, to treat the PR's automated
  review as part of the gate, and to ask every time about leftover state, sibling paths, outcome
  against intent, where errors land, and claims against code. `AGENTS.md` points to it at two
  moments: before pushing (the whole-branch review) and before calling a PR ready (the automated
  review, which a branch only has once it is pushed).

- **Region-entropy tables are written through a buffer, removing the slowest `run-all` stage.**
  Both writers in `region_entropy.rs` called `writeln!` on a bare `File`, and
  that makes one write system call per formatted piece -- 9 per row of the
  sync table, against 4 per 1,000 rows through a `BufWriter`. The TFBS sync
  table is ~520,000 rows, so about 4.7 million calls on network storage: on a
  228-sample test set that one write took a median 17 (XS1) to 22 (XS2)
  minutes of a 38 to 52 minute `run-all`, more than every other stage after
  extraction. Measured on the same storage, 520,000 rows written piece by
  piece, as `writeln!` does, take 622 s; one call per row, 79 s; buffered,
  0.4 s. Output is byte-identical, pinned by two
  byte-exact tests (verified to fail on a one-character format change), and
  each writer now flushes explicitly, so a failed final write is an error
  instead of being lost when the buffer is dropped. A change to run time
  only, but it moves the runtime baseline the fragment-model release's
  wall-time budget is measured against.

- **The clippy gate now lints test code (`--tests`).** Without that flag clippy
  checks the lib target only, so no test code was linted at all -- and in this
  repo the tests are where the invariants are asserted, which made the
  assertions the one place the linter never looked. The same blind spot as the
  unused-dependency warning, one target over: `cargo test` had been carrying
  two of these warnings as permanent noise while the gate reported clean.

  Enabling it surfaced 17 errors across five files. Eleven were mechanical --
  ten `assert_eq!(x, true)` in the bait-mask tests, one stray `mut` in
  `motif_utils`. Six were not, and are worth stating because the obvious fix
  would have been wrong: `pon_builder`'s two `SIGMA_FLOOR` bounds and `wps`'s
  correlation-ceiling check are *deliberate* assertions over constants, whose
  purpose is to fail the build if someone edits a measured constant without
  re-deriving the conclusion resting on it. clippy reads "constant" as
  "pointless"; here it is the point. Those carry a scoped `#[allow]` with the
  reason rather than being deleted.

  `fsd`'s `assert!(!(f64::NAN > 0.0))` tripped three lints at once and was
  genuinely improved rather than silenced: it now asserts that the measured
  unmeasurable spread is *unordered* against the gate's threshold -- which is
  the reason `std > 0.0` rejects it -- asked of the value actually under test
  instead of restating a property of the language.

- **`scripts/lint.sh` documented 11 where the number is 12**, describing how
  many errors appear without the two `-A` flags. Pre-existing drift of exactly
  the kind the claims registry exists to prevent, found by re-measuring instead
  of by reading.

- **CI is split by cost, and the PHI scan is no longer skipped for prose.**
  The PHI / secret scan lived in `test.yml`, so it inherited that workflow's
  `paths-ignore` for markdown. #78, which changed only `CLAUDE.md`, merged with
  Greptile as its only check -- no scan, no tests -- although the job describes
  itself as the backstop for contributors who never enabled the git hooks, and
  prose is where an identifier is most likely to be pasted by hand. It now runs
  in a new `quick-checks.yml` with no path filter at all, under the same check
  name.

  `quick-checks.yml` also runs the tests that read markdown, which `test.yml`
  was skipping on precisely the changes they check. Found by sweeping `tests/`
  for paths built to markdown rather than by reading docstrings: three files,
  none needing the Rust extension -- with krewlyzer not installed they ran in
  0.11 s. A README-only change linking a page mkdocs does not publish now
  fails; before, it skipped CI entirely. Which tests belong in that job is
  asserted by a new test that walks every test's AST, so adding a markdown
  reader without listing it fails rather than relying on someone remembering
  a comment.

  `test.yml`'s filter is now `'**.md'` instead of `'*.md'`. In a GitHub path
  filter `*` does not cross `/`, so the old pattern matched root-level markdown
  only and an edit to `.agents/rules/*.md` ran the whole suite.

  Both workflows cancel a superseded run of the same PR, and give every branch
  push a concurrency group of its own (`github.run_id`). One group per branch
  looked equivalent and was not: GitHub keeps at most one *pending* run per
  group and a new one cancels it, so three quick pushes to `develop` would
  have dropped the middle run -- and with each push scanned from its own
  `before`, nothing would ever have scanned that push. Caught in review on
  #86; `tests/unit/test_ci_concurrency.py` now pins it.

  Not changed, deliberately: a PR's path filter is evaluated against the whole
  PR diff, so resolving a conflict in a PR that changes code still runs the
  full suite. That run is correct -- the merge brings in whatever landed on
  the base since, and the result is a tree nobody has tested.

- **`scripts/run_krewlyzer_iris.sh` takes the pipeline and the reference from the operator.** It
  named one cluster's install folder, which held a username, and one cluster's reference FASTA,
  in a public repository. It now reads `KREWLYZER_PIPELINE` (the pipeline's `main.nf`) and
  `KREWLYZER_REF` (the FASTA) from the environment `sbatch` passes to the job. A setting that is
  unset or empty stops the job before `nextflow run`, with a message naming it and an example;
  there is no default to fall back to. The script's usage comment and
  `docs/nextflow/examples.md` show both, and that page's other IRIS examples now use `/path/to/`
  placeholders in place of the cluster's folders. Held by `tests/unit/test_iris_launch_script.py`,
  which submits the script through stubs of `sbatch`, `micromamba` and `nextflow`. That no
  tracked file names a folder below the cluster's data, software, scratch or home folders is
  held by `scripts/check_phi_guard.sh` (below).
- **`scripts/build_pon.sh` requires `REFERENCE`.** It fell back to one cluster's reference FASTA,
  so a build submitted without `REFERENCE` used that file without a word, and a public repository
  named the path. An unset or empty `REFERENCE` now stops the script before `krewlyzer` runs, with
  a message naming it and an example, as `build_pon_array.sh` already required it. The script's
  usage text and `docs/guides/building-pon.md`, which had listed it as overridable, say so. Held
  by `tests/unit/test_build_pon_script.py`, which submits the script through stubs of `sbatch`,
  `micromamba` and `krewlyzer`.
- **`scripts/check_phi_guard.sh` refuses a cluster's data, software and scratch folders, as it
  refused home folders.** Assertion 5 failed only on a tracked file that named a folder below
  `/Users` or `/home`, and looked nowhere else. It now refuses a name directly below any of the
  five folders it lists, in every tracked file: scripts, docs,
  tests, workflows and the generated `krewlyzer_all_docs.md`. A bare folder, a variable below it (`$USER`) and
  `/path/to/<name>` pass, since none of them names anyone. It reports the file and line and never
  the path, because the CI log is public; it reads binary files as text, and the target of a
  tracked symlink. Like assertions 2 and 3 it now probes itself: a throwaway repository with a
  synthetic path under each folder, in the shapes a pasted command takes (after a space, `=`, `:`
  or `-B`, in backticks, in a `${VAR:-...}` default, in a `file://` URL; in a script, a doc page,
  a binary file and a symlink), must be flagged, and the forms the docs use must not be. A folder
  misspelt in, dropped from or added to its list without a probe fails the probe. It greps the
  bytes the index holds for each file, so it does not read an LFS payload (plain-text BEDs among
  them) or what is inside a compressed file. Nor does it see a path added in one commit and
  removed in a later one, or a path in a commit message; and it runs in CI and by hand, not in
  the hooks.
  `tests/unit/test_output_provenance.py`, which used an invented path below a scratch folder, now
  uses `/path/to/`. The guard replaces `tests/unit/test_no_site_paths.py`, which checked three
  files and was a second list of the same folders. That test also refused a bare cluster folder
  and a variable directly below one; the guard allows both, since neither names anyone.

### Fixed

- **An assay's bundled files are found however its name is written.** `--assay XS1` looked for
  `XS1.targets.bed.gz` and the like, which a disk that tells upper from lower case does not have.
- **A Parquet table of FSD, OCF or the GC factors is written whole or not at all (#92).** The table
  was written in place, so a write that failed part way, on a full disk for one, left an empty or
  cut file where an earlier run's table had been. It is now written beside the table, under a name
  no other file has, and renamed over it, and an earlier table stays when the write fails.
- **mFSD no longer reads a contig's name as a family size.** With `--duplex`, a Marianas read on a
  contig with a colon in its name, such as an HLA allele of GRCh38, took its family size from the
  wrong fields: a fragment of 12 raw reads weighed 4.69, as one of 109 would. Such a name gives no
  family size now, and the fragment weighs 1. hg19 has no such contig, and no other weight changes.
- **Every step of a run uses the targets the run read at its start.** Each step opened the
  targets file again, and the record's digest was a read of its own. On a synthetic panel sample
  whose file was replaced after extraction, `run-all` exited 0 with 9 of 29 tables split by the
  first file and 20 by the second, under a record that named only the second. With the file deleted
  it exited 0 as if there were no panel: the total of the genome-wide FSC rose from 6,539 to
  12,731, 9 tables were missing, and the record still said `panel_mode: True`. `build-pon` built all
  22 of its baselines on the second file and named the first in the PON. The targets are now
  read once, checked, and handed to every step, worker processes included; no step takes their path.
  Every banner that names the targets now shows how many intervals they hold, as run-all's and
  build-pon's did.
  Tables and records are the same as before when the file does not change.
- **The blacklist applied is the one recorded, and one krewlyzer cannot read is refused.**
  Extraction read the file to apply it and again for the record. On a synthetic panel sample whose
  blacklist was replaced after extraction, `run-all` exited 0 with the right tables under a record
  naming a blacklist that was not applied. It is now read once, as the targets are, and what was
  read goes to extraction, to a PON build's worker processes and to the record. A line extraction
  could not read was skipped without a word: a blacklist with spaces for tabs removed nothing (4,000
  fragments kept instead of 2,000) and was recorded as applied. `extract`, `motif`, `run-all` and
  `build-pon` now stop before any work on a line with fewer than 3 tab-separated fields, a coordinate
  that is not a whole number or is above 2147483647, or an end not past its start, and name the file
  and the line. Both bundled blacklists pass, and an empty file or `/dev/null` still excludes
  nothing. The log says how many regions the blacklist holds.
- **Breakpoint motifs on a soft-masked reference are counted (#92).** A FASTA with its repeats in
  lower case gave motifs such as `AAaa`, and the tables, which hold only A, C, G and T, dropped
  them without a word. Reference bases are now read in upper case. A FASTA that is all upper case
  gives the same tables as before; GC and end motifs were not affected.
- **TFBS and ATAC count each fragment in one population's table, and `region-entropy` writes
  what run-all writes (#100).** In panel mode the main TFBS and ATAC tables counted every
  fragment, on-target ones included, so they moved with each sample's on-target share.
  run-all's `.ontarget` tables read the bundled `xs1`/`xs2` site subsets, whatever targets the
  run was given, and were not written for another assay or for targets given without one;
  `region-entropy`'s counted on-target fragments at every site, so the two routes disagreed.
  Now a panel's main tables count its off-target fragments at every site (a WGS run's, every
  fragment), and its `.ontarget` tables its on-target fragments at the sites its own targets
  overlap, each corrected with its own population's GC model; one Rust pass reads the sites for
  both. A table no fragment reached is not written, and the record says why. `tfbs_ontarget`
  and `atac_ontarget` are stages of their own (`{stage}_status`, `{stage}_error`), and an
  earlier run's copy of their tables is removed, as for every target split (#143). `tfbs` and
  `atac` record `unavailable` when no fragment was counted at a site or the sites file is
  missing, and run-all removes an earlier run's main table once its record says so.
  `region-entropy` now runs run-all's code (`run_features`): it writes the `.sync` tables,
  leaves no `*.raw.tsv`, and its Nextflow module publishes the `.sync` tables. A
  `--tfbs-regions` or `--atac-regions` file that is missing now stops it (exit 1), where it
  skipped that feature with a warning that the genome had no sites. It records the PON it
  scored with as the other fragment tools do, whether or not the PON had a baseline for each
  label. The tool-level parity tests now fail when one route writes a table the other does
  not.

  > **Output change:** a panel's `TFBS` and `ATAC` values change (off-target fragments only), and
  > so do its `.ontarget` tables (the sites its own targets overlap). build-pon refuses a donor
  > whose record has no `tfbs_ontarget_status` or `atac_ontarget_status` (rerun it), and
  > requires a donor's on-target TFBS and ATAC tables when its record says those stages ran.
  > Rebuild the PON: one built before this change holds main TFBS and ATAC baselines from
  > every fragment, and on-target ones from the bundled site subsets.
- **OCF counts each fragment in one population's table, and the `.OCF.offtarget` tables are
  gone.** In panel mode the main OCF table counted every fragment, on-target ones included, so
  it moved with each sample's on-target share, and a third pair of tables, `.OCF.offtarget`,
  counted the off-target ones. The docs described `.OCF.ontarget` as read at a panel-filtered
  subset of the OCF regions; no code filtered them. Now a panel's main `.OCF` and `.OCF.sync`
  count its off-target fragments (a WGS run's, every fragment) and `.OCF.ontarget` its
  on-target ones, at the same regions, each corrected with its own population's GC model. A
  table no fragment of its population reached is not written, and the record says why: `ocf`
  is a stage of its own (`ocf_status`, `ocf_error`) and records `unavailable` when no fragment
  was counted at an OCF region or the genome has no OCF regions (they ship for GRCh37 only),
  where run-all skipped OCF on such a genome and recorded its split stages as not requested.
  run-all removes an earlier run's main table once its record says so; the on-target pair is
  removed in the pass, as for every target split (#143). The pass now reports the tables it
  wrote: one it reports but that is not on disk records `failed`, where a missing main table
  was only logged, and both splits were recorded `failed` whenever the pass left no table at
  all, a pass that counted no fragment included. A failure to remove OCF's temporary folder is
  logged, where it was ignored. The Nextflow `ocf` module's main tables are now optional, and neither
  module declares the off-target tables.

  > **Output change:** a panel's `OCF` values change (off-target fragments only), and no
  > `.OCF.offtarget` table is written; read `.OCF`. The PON's `ocf_baseline_offtarget` block is
  > gone: `ocf_baseline` is built from the donors' main tables. build-pon refuses a donor whose
  > record has no `ocf_status` (rerun it). Rebuild the PON.
- **A panel's WPS tables hold one population each, split by reach.** `WPS` and `WPS.panel`
  counted every fragment near their anchors, so capture moved both as much as the sample did, and
  the pipeline measured `WPS` over the assay's own anchors when `--asset_dir` was set. Now each
  genome-wide anchor belongs to one table: `WPS.panel` holds those with a target within reach, over the
  on-target fragments, and `WPS` the rest, over the off-target ones. Reach is how far past a target an
  on-target fragment can change the score, worked out from the fragment lengths and windows WPS
  uses: 239 bp past the anchor's window for the nucleosome stream. The panel table follows the
  run's targets, not its assay, so it exists for any panel and on GRCh38; without targets there is
  none, whatever the assay, and run-all records `panel_wps_status=not_requested`. One no on-target
  fragment covered an anchor of is not written, and the record says why (`unavailable`).
  - `WPS.panel` gains `reachable_nuc` and `reachable_tf`: the bins an on-target fragment can reach.
    The rest have no WPS (NaN, where they held 0), and the baselines, z-scores, amplitude and shape
    read the others alone. `wps_phase_shift_bp` is searched where enough bins are left, and
    `wps_phase_at_search_limit` marks an end of that search too.
  - The panel anchors' amplitude and shape have baselines of their own in the PON's
    `wps_shape_baseline`; they were scored by the genome-wide table's rows.
  - `WPS_background` leaves out the Alus with a target within reach, whose captured fragments
    made up an estimated 59% (XS1) and 24% (XS2) of the stack, and the run logs how many: about
    0.15% of them for MSK-ACCESS.
  - `--wps-anchors` (Nextflow's `--wps_anchors`) with a panel's own anchors, which the docs
    recommended for MSK-ACCESS (`xs1.wps_anchors.bed.gz`), is refused, naming the file: all of them have a
    target within reach, which leaves the main table none. Leave the option out. A main table with
    no row for another reason is a WARNING, where it was logged as done and, with a PON, blamed
    on the PON.

  > **Output change:** a panel's `WPS`, `WPS.panel` and `WPS_background` change, and `capture_mask`
  > is gone from both WPS tables. A bin of `WPS.panel` out of reach is NaN: reduce its profiles with
  > a NaN-aware mean. WGS values do not change, but for `stacked_wps_tf` (see Fixed). Rebuild the
  > PON: its WPS baselines were built from the old tables.
- **Each fragment is corrected with its own population's GC model.** The unified pipeline (FSC,
  FSR, FSD, OCF, WPS) corrected every fragment with the off-target model, its `.ontarget` tables
  included, so a panel's on-target fragments were weighted for the off-target fragments' GC bias,
  and panel WPS corrected every fragment with the on-target model. Each fragment is now weighted
  by its own population's model: an on-target one by the on-target table, any other by the
  off-target one (a WGS run's genome-wide table). A population without a table runs uncorrected,
  never with the other's. A tool on the unified pipeline over a panel's targets now holds the
  on-target table to the sample's record too, and stops before any work when they differ: `fsd`
  ran on when the on-target table was gone.
- **A panel's gene FSC counts its on-target fragments only.** `FSC.gene`, `FSC.regions` and
  `FSC.regions.e1only` counted every fragment whose midpoint fell in a gene, off-target ones
  included, corrected them all with the on-target GC model, and divided each gene's
  `normalized_depth` by all of the run's fragments. They now count only the fragments that share a
  base with a target, and normalize by those. Without targets every fragment still counts.
  > **Output change:** a panel's gene and region FSC counts, ratios and `normalized_depth` change.
  > Rebuild the PON: its `fsc_gene_baseline` and `fsc_region_baseline` were built from the old
  > counts.
- **A panel's region MDS counts its on-target fragments only.** `MDS.exon` and `MDS.gene`
  counted every fragment in an exon, off-target ones included; the targets `region-mds` took
  were compared with the PON and selected nothing. It now counts only the fragments whose span
  shares a base with a target, and is held to the folder's recorded targets whether or not it
  scores. Without targets every fragment still counts. `build-pon` from BAMs counts its donors
  the same way: it runs run-all's region MDS on the build's targets, where it had a pass of its
  own that took none, so a panel PON's region MDS baselines counted every fragment in an exon.
  > **Output change:** a panel's `MDS.exon` and `MDS.gene` values and `n_fragments` change.
  > Rebuild the PON: its `region_mds` and `region_mds_exon` baselines were built from the old
  > counts.
- **The Alu background's TF stack is measured.** `stacked_wps_tf` and `mean_wps_tf` were 0 in
  every sample: both streams were stacked over the nucleosome's 121-base window, which no TF
  fragment (at most 80 bp) spans. Each stream now uses its own. `validate-output` checks both
  stacks, which it did not.
- **The PON's WPS baseline reads a missing bin as missing.** A bin a donor's table stored as null,
  as pandas writes NaN, was read as 0, and the baseline's mean and spread there came from it.
- **A single tool exits 1 when a stage it asked for fails.** `fsc` with an assay whose gene FSC
  failed and `region-entropy` whose TFBS or ATAC failed each logged
  a WARNING, recorded the stage `failed` and exited 0, with the table missing; `region-entropy`
  had exited 1 when it called Rust itself. Each now exits 1 once the record is written, naming
  the stage and the error's class. run-all and `build-pon` still carry on past a failed stage.
- **`validate-output` no longer fails an unscored cohort on TFBS's and ATAC's `z_score`.** The
  column is NaN without a PON, so in a cohort run with `--skip-pon`, or with no PON, it was alike
  in every sample and reported as an ERROR (`'z_score' is identical in all N samples`), four times.
  It is now declared empty by design in a sample no PON scored, and a cohort of those is a SKIP
  citing why. A sample whose record says a PON scored it is judged as before, so a PON with no TFBS
  or ATAC baseline, which leaves the column empty in every sample, is still an ERROR.
- **No GC model stands in for the other population's.** A panel with no on-target table (too few
  on-target fragments to fit one) corrected the panel TFBS and ATAC sites, and the on-target half
  of region-entropy's target split, with the off-target table, whose GC bias is not theirs. They
  now run uncorrected, as every other on-target table does, and the warning says so instead of
  naming a fallback.
- **A population without a GC model is not scored against a PON.** A panel whose on-target
  fragments were too few to fit a model ran them uncorrected and still z-scored them against the
  PON's baselines, fitted to GC-corrected donors, so the sample's GC bias read as signal under
  `pon_applied=True`. run-all (after extraction, before any table is scored), the tools on the
  unified pipeline and `region-entropy` now refuse a PON for such a run, naming the population, as
  they refuse one under `--no-gc-correct`; `--skip-pon` writes the features unscored.
- **The on-target GC model is fitted against its targets, not the genome.** Its expected counts
  were the genome-wide reference's, so it took the targets' own GC composition for bias and
  removed it too: on the PON donors' panels it inverted the on-target GC bias instead of flattening
  it, AT-rich targets corrected far above GC-rich ones. Extraction now counts the fragments its
  targets could yield (each length bin's midpoint, inside the contig, clear of the blacklist, at
  its own GC) and fits the on-target model against them; the off-target model keeps the genome's.
  It counts them only with GC correction on: under `--no-gc-correct` no model is fitted. The
  `expected` column of `.correction_factors.ontarget.*` holds these counts. Every on-target
  feature changes, so every PON is rebuilt before the release that ships this.
- **A sample's GC tables are scored against a PON only if a release at its floor fitted them.** A
  factor table says nothing of how it was fitted, so a BED extracted before the on-target model was
  fitted against its targets, scored against a PON rebuilt since, read the difference as signal.
  Extraction now records its release beside the BED (`extraction_krewlyzer_version` in
  `{sample}.metadata.*`), and run-all, the tools on the unified pipeline and `region-entropy`
  refuse a PON for tables whose extraction recorded none or a release below the PON floor, or
  whose record cannot be read: re-extract, or pass `--skip-pon`. `KREWLYZER_ALLOW_OLD_PON` lifts
  it as it lifts the PON's own check.
- **No help text or log line says a panel's GC model uses off-target fragments only.** `-T` on
  `extract` and `run-all` said so, and extraction logged it on every panel run; each population
  has its own model.
- **The help and the GC guide no longer say a PON corrects GC.** `--pon-model` on `fsc`, `fsr`,
  `run-all` and `check-pon` read "for hybrid GC correction" or "for GC correction and z-scores",
  and the guide described a PON correction followed by a residual LOESS: no code does either. A
  PON's baselines are fitted to donors corrected the same way, and FSC and FSR divide by them.
  The guide's description of the fit was also of another one (17 bins of 20 bp, a LOESS of
  counts, `expected / observed`): it now gives the fit as the code runs it, with every number it
  quotes asserted against the code, and the extract, panel-mode and JSON output pages say each
  population's model is fitted against its own expected counts.
- **mFSD weights each fragment by its own population's GC model, at the fragment's GC.** run-all
  gave mFSD one table for the whole run (the on-target one on a panel), and a fragment whose
  right-hand read carried the evidence was looked up at that read's GC instead of the fragment's.
  mFSD now takes both tables and the targets, as every other table does: a fragment sharing a base
  with a target by the on-target model, any other by the off-target one, at the GC extraction
  computes for the fragment, from either read. This moves `REF_Weighted`, `ALT_Weighted`,
  `NonREF_Weighted`, `N_Weighted` and `VAF_GC_Corrected` only; counts, sizes, KS and LLR are
  unweighted. `krewlyzer mfsd` takes `--correction-factors-ontarget` and the targets
  (`--target-regions`, `--assay`, `--genome`, `--skip-target-regions`), compared with the
  sample's record, and tool-level Nextflow gives it extraction's tables and the sample's targets
  (it gave none).
- **A malformed targets file is refused on every route, before any work.** Each tool checked an
  explicit `--target-regions` by its first 10 lines, and the bundled targets an assay resolves to
  not at all; `build-gc-reference` read its `--target-regions` only after its genome-wide steps,
  minutes in; `krewlyzer validate --genome ... --assay ...` recorded a bundled gene or targets
  file that failed its check as not available. Every route now resolves its targets through one
  check, by the one reader (`rust/src/region_file.rs`) that the digest uses: a line with fewer
  than 3 tab-separated fields, a coordinate that is not a non-negative integer or is above
  2147483647, an end before its start, an end equal to it (a zero-length entry covers no base, so
  no fragment could be on-target by it), or a file with no interval is an error naming the file and
  the line. Blank, `#`, `track` and `browser` lines are skipped. The startup banners of run-all
  and build-pon count the targets' intervals by that reader; they counted lines not starting with
  `#`, and showed no count on an error.

- **A fragment is on-target by one rule in every table.** FSD, FSC, OCF, region entropy,
  extraction's off-target GC model, the on-target GC regions and the WPS edge mask each read the
  targets file with their own code, and they disagreed on a zero-length entry (`start == end`; the
  bundled XS1 targets held four). FSD, FSC, OCF and the edge mask took one as a base; extraction,
  region entropy and the on-target GC regions as a point that a fragment spanning it overlapped. A
  fragment beside one was on-target in some tables and off-target in others. All of them now read
  the targets through the one reader, by one rule: a fragment is on-target when it shares at least
  one base with a target. A zero-length entry covers none, and is refused (above). Every reader of
  fragments, regions and targets also names a contig by one rule, without its leading `chr`: some
  dropped every leading `chr` and some only the first, so a contig named `chrchr1` was `1` to the
  fragment reader and `chr1` to the targets reader, and no fragment on it was on-target. The
  on-target GC regions also dropped one when they read a region and another when they matched it,
  so they kept none on such a contig. No contig of hg19, GRCh37 or hg38 is named so. The edge mask
  also keeps every contig; it kept only 1-22, X and Y. WPS reads anchors only on those contigs,
  from any anchors file, so no WPS value changes.

- **Scoring refuses a PON built on other targets than the run's.** A PON records the targets
  its donors were run on, but no route compared them with the run's: a panel sample was z-scored
  against a PON built on other targets, a WGS PON or none at all, under `pon_applied=True`, and
  run-all only warned when one side had targets and the other did not. Every route that scores
  (run-all, the fragment tools, region entropy, motif and region MDS), and
  `check-pon`, now compares the PON's targets digest with the run's before any work, and refuses
  a difference with an error naming the PON and both targets files. The digest is of the parsed intervals, so the same targets gzipped,
  `chr`-named or in another order agree. A panel PON that records no digest is refused on every
  run, a WGS run included, by an error that opens with that reason. **Every bundled PON records
  none, so every run that resolves one is refused until they are rebuilt,** and the pipeline's
  PON check stops a launch with such a row before any sample starts; `--skip-pon` (`--skip_pon`
  in the pipeline) writes the features unscored meanwhile, and no setting lifts the refusal.
  `region-mds` takes `-T` and `--skip-target-regions` for this, resolved as every tool resolves
  them and, when it scores, compared with the sample folder's record as every tool compares
  them, and the pipeline's tool-level Region-MDS is given the sample's targets, as the PON check
  is. The targets select no fragments: Region MDS still counts every fragment. Run-all and the
  fragment tools print this error with each name as it is named, as run-all prints every
  refusal on loading a PON and the fragment tools their refusal of other settings than the
  sample folder's: a name with brackets lost them.

- **A PON the samples would refuse stops the pipeline before any sample starts.** Each sample
  resolves and loads its PON before any work, and stops on one it cannot score against: a
  `--pon-model` that is not there, one it cannot load, one older than the version floor, one
  built for another assay, or one built on other targets than the run's; and, scored or not, on
  targets it cannot resolve, such as an XS1 or XS2 row's on hg38. Under the institutional
  profile's policy, three retries and then `ignore`, that refusal, made by every sample, became a
  run that ended 0 with no samples. The new `krewlyzer check-pon` takes run-all's PON and targets
  options (`-P`, `-A`, `--pon-variant`, `-G`, `-T`, `--skip-target-regions`, `--skip-pon`), resolves them as
  the samples do, the targets with a PON or without, loads the PON by the code the samples use,
  and exits 1 on a refusal. The pipeline
  runs it once for each setting a row with a BAM or a BED runs with, its assay, its PON (a row's
  `pon` or `--pon_model`) and its targets (a row's `targets` or `--targets`), given as the modules
  give them, with `--pon_variant`, `--genome`, `--skip_target_regions` and `--skip_pon`, so an assay's bundled PON
  and targets are checked as the samples will load them. An XS1 or XS2 row on hg38, where no PON
  or targets are bundled (they are GRCh37 only), stops the launch at its check unless it names
  targets of its own (its `targets` or `--targets`), where each of its samples refused them;
  with them and no PON of its own it runs unscored, which its check says only in the task's
  output. Only a row with a BAM or a BED is
  scored: a `meth_bam`-only row's `pon` is not checked. Every sample waits until each check has
  finished. A refusal of any one setting stops the whole run with its reason, the samples with
  other settings included: `KREWLYZER_CHECK_PON` is `terminate` in `nextflow.config`, as
  `SPLIT_MAF` is, and a check that a site's own `withName` policy ignores
  instead still holds every sample, as the run counts the checks that finished. With
  `--skip_pon` no PON is checked, and the targets still are, as each sample still resolves them;
  a row with no assay, PON or targets is not checked. `validate-pon` is
  unchanged: it reports how a PON was built and never stops a run. Container runs use the last
  release's image, which has no `check-pon`, so until the next release a container run with a PON,
  an assay or targets stops at the check, under `--skip_pon` too.

  The pipeline no longer looks up an assay's PON or targets under `--asset_dir`. It looked for
  `pon/GRCh37/<assay>.pon.parquet`, a name the shipped PONs do not have, and ignored
  `--pon_variant`, and for `targets/GRCh37/<assay>.targets.bed`, where the shipped targets are
  `.bed.gz`: with the shipped data it found neither, warned, and krewlyzer resolved them in each
  task. krewlyzer alone resolves them now. A folder of
  uncompressed targets laid out as the pipeline looked for them is no longer read: name its
  file in the row's `targets` or `--targets`.

- **Every scoring tool refuses a PON built for another assay, as run-all did.** A PON's
  baselines are fitted to donors of one assay, so a sample of another scored against it is
  compared with regions it was not measured on, under `pon_applied=True`. run-all refused it;
  `fsc`, `fsr`, `fsd`, `wps`, `ocf`, `motif`, `region-entropy` and `region-mds`, given `--assay`
  and a PON that records another, scored against it with no warning. The refusal is now made
  where every route loads its PON, before any work, and names the PON and both assays. Assays
  compare without case; a run or a PON naming no assay is not compared. run-all reports any
  unusable PON (unreadable, older than the version floor, or of another assay) as an error line;
  it showed a traceback for the first two. That line, and motif's and region-entropy's, names the
  PON as it is named: brackets in a name were read as markup and dropped.

- **The tool-level OCF, region-entropy and UXM modules no longer take the reference.** Each
  declared a `path fasta` input its command never used: `krewlyzer ocf`, `region-entropy` and
  `uxm` read no reference. OCF and region-entropy correct GC with extract's factor tables, which
  they look for beside the BED, and UXM reads the bisulfite BAM and its markers. Every task of
  the three staged the FASTA all the same, and each module read as if its tool used it. The input
  is gone, and so is its argument in the tool-level subworkflow's three calls. A `-resume` of an
  earlier tool-level run therefore runs these three tasks again: their inputs changed. Passing
  the reference on would have been worse than leaving it unused: OCF's `-r` is `--ocr-input`, so
  a FASTA given as `-r` is checked as a region BED and refused, and every OCF task would fail.
  The module now says so at its input. New tests hold every tool module to the first part. Each
  path input a module declares is named by its command, or is one the tool looks for beside
  another input of the same tuple: a BAM's index, and extract's factor tables beside the BED.
  Each call in the subworkflow passes as many arguments as the module declares inputs. Nextflow
  checks that too, at launch and under `nextflow lint`, which CI's `nextflow-lint` job runs; the
  test needs no Nextflow. The tests read names, not flags: an input passed under an option that
  means something else passes them, and passes the flag check too when the tool has that option,
  as OCF has `-r`.
- **Tool-level Nextflow mode runs WPS.** The WPS module passed the reference as `-r`, which
  `krewlyzer wps` does not take, so with `--use_runall false` the WPS task failed at once ("No
  such option '-r'") on every run: the pipeline requires `--ref`, and the subworkflow handed it
  on. WPS reads no reference: the only GC tables it uses are the ones extraction fitted beside the
  BED, when there are any. The module no longer takes the FASTA, and the tool-level subworkflow no
  longer hands it one. The check that every flag a module passes is an option of its tool read
  only `--long` flags; it now reads single-dash ones too (`-r`, and `-mq` whole). A stub run
  executes no tool, so it could not see this either.
- **A log written to a file keeps each line whole (#110).** Every command logs through Rich, which
  in a file (a SLURM or Nextflow log) laid each record out at 80 columns: it wrapped every longer
  line, padded each line to the width and left the time blank where it repeated. The
  `--from-outputs` command `build-pon` prints could not be pasted, the banner's `COMMAND` line was
  split, and a grep found only the first piece of a warning. Where stderr is not a terminal, a record is
  now its time, level and message on one line (`2026-12-14 19:05:38 INFO     ...`), each further
  line of the message as logged; a terminal keeps Rich's layout. The fourteen command modules
  that each set up the handler now call one function, `configure_logging`, so which of them is
  imported first no longer decides the format.
- **`build-pon` names each donor one way, and checks the sample list before it extracts any
  (#110).** A donor's name was its file name with `.bed`, `.bam` and `.cram` replaced anywhere in
  it, so `S1.bammy.bam` was the donor `S1my`. It is now the file name without one input extension,
  from the end only. The cohort digest cut each name at its first dot, so two cohorts whose donors
  differed after it had one digest; it is now of the names whole. A donor given twice (the same
  BAM twice, two files of one name in two folders, or a BAM and a BED of one donor) was built from
  twice and counted twice in `n_samples`, with no warning: the build now stops before extracting
  any donor, naming the donor and its count, `--allow-failures` or not. `--from-outputs` stops the
  same way on two folders of one donor. An input that does not exist failed only in its turn,
  after the donors before it were extracted: it is now named, by its donor's name, before any
  extraction, and the build stops, or with `--allow-failures` goes on without it.
- **A PON rebuilt from the same kept donors has the same `pon_digest` (#110).** Two
  `build-pon --from-outputs` builds of one cache, by one code, wrote six blocks in a different
  row order each time: FSD and WPS, on and off target, the WPS shape block and the Region-MDS
  gene block. Their builder filled them from hash maps. `pon_digest` hashes the rows in file
  order, so a sample folder scored against one build refused a feature tool run with the other,
  and run-all reused nothing cached under it. Those blocks now list their rows in key order: arm,
  anchor, gene.
- **One cohort gives one PON, by either route and in any order (#110).** The build from BAMs
  collected its donors' inputs in memory, in the order they finished, by checks of its own, while
  `--from-outputs` read the kept folders by name and refused a donor by name. A baseline sums over
  donors in the order they are read, so the same cohort listed in another order, or built in
  parallel, gave a PON with other values (`short_std`, for one), and so could a rebuild from the
  kept cache, which read them by name. The two also admitted different donors: a donor with a table without rows, such
  as an empty Region-MDS gene table, stopped the build from BAMs, `--allow-failures` or not, where
  `--from-outputs` refused it and went on without it. Both routes now read their donors' folders by
  one function, in the order of their donors' names as each folder's record gives it, so a cache
  copied under other folder names builds the same PON too. A donor the build cannot use is named with why
  (`skipping {sample}: {sample}.ATAC.parquet: has no rows`), and the build stops unless
  `--allow-failures` goes on without it.
- **A rerun keeps no earlier table of a stage it did not run.** When run-all recorded a stage as
  `failed`, `unavailable`, `no_variants` or `not_requested`, the tables an earlier run had written
  for it stayed in the folder and were read as this run's: `features.json` published an earlier
  variants file's mFSD rows beside a rerun whose variants file had none, downstream read
  `MDS.gene` beside a region-MDS that failed and `TFBS` beside a rerun under `--no-tfbs`, and
  only `validate-output` said otherwise (`STAGE.STALE_TABLE`, `STAGE.UNEXPECTED_TABLE`). run-all
  now notes the stage tables in the folder before it writes anything and, once it has written the
  whole record, removes, in every format, those of each stage the record says did not run that
  are still unchanged, with a WARNING naming each. What a stage wrote in this run before it failed
  (gene FSC's tables, when its z-score or first-exon step fails) is this run's: it stays, and
  `validate-output` reports it as `STAGE.STALE_TABLE`. A table a single tool added for a stage
  run-all then does not run goes too: run-all's record had already replaced the tool's `ran`. A
  table that cannot be removed stops the run with exit 1, naming it, the record already written.
  A rerun without `--generate-json` writes no `features.json`, so one an earlier run wrote stays
  as it was. The TFBS and ATAC `.sync` tables and their on-target copies are now declared under their
  stages, so this covers them too: `features.json` had published an earlier run's beside a TFBS
  or ATAC stage that did not run, and nothing reported them. `validate-output` lists them as
  tables without column rules yet, and so reports a run without targets missing their on-target
  copies, as it does the on-target tables (#110).

- **One fragment file gives the same tables, bit for bit, on any number of threads (#110).**
  FSC, FSR, FSD, WPS and its Alu background, OCF, gene and exon FSC, and TFBS/ATAC entropy are
  counted by one engine, which reads the fragment file in chunks. It split each chunk among the
  threads as they took work from each other, so a GC-weighted count was summed in a different
  order in every run and differed in its last digits: two extractions of one BAM wrote different
  tables. Each chunk is now cut into pieces of a fixed size, each piece is counted on one thread,
  and the pieces are added in order, so the order of every sum is the input's alone. These
  passes are also faster on several threads. In a test of 8 million fragments on 8 threads, the
  FSC, FSD, WPS and OCF pass took 17 s instead of 146-165 s, and FSC with TFBS and ATAC took
  13 s instead of 213 s and 0.7 GB of memory instead of 2.4 GB. On one thread they took as long
  as before, and up to 0.35 GB more memory.
- **A fragment file cut short or damaged is an error, not part of a sample.** The commands that
  read `{sample}.bed.gz` (fsc, fsr, fsd, wps, ocf, region-entropy, and run-all reusing its BED)
  took any read error for the end of the file: they counted the fragments before the damage,
  wrote every table and exited 0. A BGZF file cut between two blocks raised no error at all,
  in any reader: every line it holds decompresses, and only its missing end-of-file marker shows
  the rest is gone (`bgzip -t` only warns). A `.gz` of 0 bytes read as an empty file. Each now
  stops before writing a table, naming the file: `S.bed.gz is cut short: it has no BGZF
  end-of-file marker ...`, `S.bed.gz is empty (0 bytes) ...`, or `S.bed.gz cannot be read past
  its first N fragments (InvalidData) ...`. The same check refuses a bin, region, target or
  marker `.bed.gz` cut between blocks.
- **A GC factor table, GC reference regions or an mfsd variant file cut short is an error too.**
  Each had its own decoder, and none checked the BGZF end-of-file marker: a `bgzip`ped table or
  `.vcf.gz` cut between two blocks loaded its first rows, and mfsd scored part of the sample's
  variants, exit 0. All three now open through the fragment file's reader, which reads the
  compression from the content rather than the name. A damaged variant file's error now names it
  (`mfsd: v.vcf.gz cannot be read past line N ...`). A gzip file named without `.gz` is now
  decompressed by every reader, and by the command line's check of the BEDs it is given, which
  refused one as not text; a file named `.gz` that is not gzip (an unfetched Git LFS pointer,
  say) is refused with that reason rather than the decoder's. These readers now need a file they
  can seek in: a pipe is refused, though nothing in krewlyzer or its pipeline passes one.
- **A target-regions, exclude-regions or GC factor table error says why, and names the file
  alone.** `wps -T`, and `build-gc-reference -e` and `--target-regions`, wrapped the reader's
  error in their own, which printed only "Failed to open ...: <full path>", without the reason;
  the target-regions error called the file "exclude regions". A GC factor table's errors, and
  those of mfsd, the fragment commands, region entropy and gene FSC for one they could not load,
  printed its full path, whose folders are named for the sample. An input the reader cannot read
  at all (a folder, say) now says why too.
- **run-all no longer records a damaged variant file as holding no variants.** It counted the
  variants with Python's own gzip reader before running mFSD, and that reader takes a 0-byte
  `.vcf.gz`, or a `bgzip`ped one cut after its header, for a file of none: it recorded
  `mfsd_status = no_variants`, which `validate-output` accepts, and wrote no mFSD table. It now
  counts them with mFSD's own parser, so such a file records `failed` and the log names it. A MAF
  whose every row mFSD skips (an allele that is not a nucleotide) now records `no_variants`, where
  mFSD ran and wrote a table of no rows. mFSD asks a MAF's header for the allele columns only when
  it has a row to read: a header with no rows is no variants whatever its columns, as in the
  placeholder the pipeline writes for a sample without a MAF, which `mfsd` refused.
- **build-pon stops on one error line, not a traceback (#110).** A table a baseline could not
  use, a baseline that came out empty, a PON short of a block, and a donor that failed ended in
  a traceback, and a donor's failure was reported with the error's message. An operating
  system's error names the whole path of the file, and sample folders are named for the
  patient. Each now ends in one error line and exit 1. The line names a file by its name only,
  and a donor that failed for another reason by the error's class (`{sample}: failed
  (OSError)`); `--verbose` adds the traceback. The same holds for the per-donor line when its
  motif tables cannot be written. The Region-MDS baseline no longer turns every error into a
  `RuntimeError` holding its message: a bug keeps its own traceback, without local variables.
  A parallel build names each donor that fails, and the line saying why it stopped comes last:
  it was printed at the first failure while the rest of the queue ran on, and a second donor
  that failed was never named. A worker's own timeout error is reported with its class, not as
  `--sample-timeout` expiring. A table the builders written in Rust refuse (FSD, WPS and
  Region-MDS) still ends in a traceback, which names the file by its name only.
- **A crash prints no local variables (#110).** Typer printed local variables in a traceback
  by default before 0.23.0, and krewlyzer allows Typer 0.15.0 and later. A local
  can hold the path of a sample folder, which is named for the patient. The CLI now leaves them
  out whatever Typer is installed.
- **A PON that is missing a block is not written (#99).** The Region-MDS (gene and exon) and
  gene and region FSC baselines were dropped with a warning when their builder failed, the WPS
  background baseline returned None on any failure but a refusal, and a baseline that came out
  empty was simply not written. Either way `build-pon` wrote a PON without the block and exited
  0, for `validate-pon` to refuse afterwards (`PON.BLOCK_MISSING`), or for a run that skips the
  gate to apply. A baseline whose builder fails now stops the build. Before writing, the build
  checks the PON against the blocks it should hold, the list `validate-pon` checks
  (`expected_blocks`: the core ones, the on-target ones in panel mode, the BAM-only ones for a
  cohort read from BAMs), and against the model's own validation, which only warned. Short of
  either, it exits 1 and writes nothing, naming each missing block and the donors its input
  came from. This replaces the error the in-process build logged when no donor wrote a
  Region-MDS table, and went on.
  > **Behaviour change:** a build from BAMs for an assay with no bundled gene BED (the panels'
  > are GRCh37's) now stops here, with `no region_mds block (... region_mds unavailable ...)`,
  > where it wrote a PON that `validate-pon` refused.
- **`validate-pon`'s JSON report says how many models it checked (#99).** It wrote
  `n_samples: 0` and an empty `samples` list whatever it checked, as its console summary once
  read "0 sample(s)". It now writes `n_models` and `models`, the file names of the PONs it
  checked, in their place. `validate-output` and `validate-cohort` reports are unchanged. Test:
  `tests/unit/test_validate_report_lines.py`.
- **The PON builders refuse a table they cannot read, and the WPS one no longer loops on one
  (#99).** The Rust readers behind the FSD, WPS and Region-MDS baselines skipped, with an INFO
  line, a table they could not open or read, and fitted the rest; the WPS reader retried a page
  damaged past its footer without end, so the build never finished. Each now refuses the table
  by its file's name and the cause, `{file}: cannot be read (...)`, and a table that reads
  without what its baseline is built from: no size-bin columns (FSD), no `region_id` column
  (WPS), no `gene` or `mds_mean` column (Region-MDS, which took a table without `gene` by its
  first column), or no lines at all. The WPS-background builder, which left a table without
  `group_id` out, refuses it too. The GC model skipped a sample without its `gc` curve and
  counted it; it refuses a sample without any of its four curves. A table handed to those
  readers that is missing or has no rows is refused by name, where it was left out and named
  only when no table read. In a build from BAMs, each donor's GC, FSD, OCF and FSC tables were
  read in a `try` that logged a failure at DEBUG and left the donor out of that input, and a
  table without the columns its input is built from was passed over without a line, while the
  PON counted the donor. They are now read and shaped by the code `--from-outputs` uses, and one
  the build cannot read, cannot find, that has no rows, or that lacks those columns stops the
  build by its name,
  with or without `--allow-failures`. A TFBS or ATAC table that sample processing cannot read
  back, or that gives no label and entropy, fails that donor: the build stops, or with
  `--allow-failures` builds without it. One was logged as a warning, or on target not at all,
  and left out. Tests: `tests/unit/test_build_pon_from_outputs.py` (each Rust builder given a
  missing, empty or damaged table, in a subprocess with a timeout),
  `tests/unit/test_rust_readers_take_plain_tsv.py` and
  `tests/invariants/test_pon_build_temp_folder.py`.
- **A PON records how many donors each baseline was built from, and `validate-pon` holds each
  to the floor (#99).** `n_samples` counted the donors with a GC table, and said nothing of a
  baseline that a stage had left short: a model of 21 donors could hold an on-target OCF
  baseline fitted to two, and pass. (The gene FSC, Region-MDS and WPS blocks count donors per
  entry, which `validate-pon` already checked; the rest count none.) The PON now records, per baseline, how many of its donors
  it was built from and why it left out any of the rest (`baseline_donors`, JSON in the
  metadata row), and the build log names each baseline left short. `validate-pon` fails a
  baseline built from fewer than 3 donors (`PON.BASELINE_FEW_DONORS`), and warns for a model
  that records no counts (`PON.NO_DONOR_COUNTS`), as every model built before this does. Every
  donor is either in a baseline's input or left out of it with a reason; one in neither stops
  the build. `n_samples` is the donors the PON was built from: the in-process build (from
  BAMs) counted, in its cohort digest, a donor that failed under `--allow-failures`. That build
  also takes a stage's tables only from a donor whose record says the stage ran, as
  `--from-outputs` does, so a rebuild from its kept cache leaves a donor out of the same
  baselines for a stage that did not run. A table that a stage which ran should have written,
  and did not, is still met differently: `--from-outputs` refuses that donor whole, and the
  in-process build does not, so such a rebuild can hold fewer donors.
- **A PON donor must have been made with the build's genome, assay and target BED (#99).**
  `build-pon` held a donor it does not extract, a BED or a `--from-outputs` folder, to the
  build's blacklist and read filters only: a donor run on another genome, for another assay or
  with another panel's target BED entered the baseline, exit 0. Its record must now name the
  build's genome and target BED (by its intervals, `target_regions_sha256`, never by path or
  name),
  and a `--from-outputs` donor the build's assay; a donor made with another, or whose record
  does not name one, is refused by name with both values. A record from before the target BED's
  digest is refused, and must be rerun. run-all's E1 setting (`fsc_e1_aggregation`), which made
  the gene FSC tables, must be named and agreed on by every `--from-outputs` donor, or the build
  stops, even with `--allow-failures`, as for two blacklists without `-x`. The PON records the
  target BED's digest (`target_regions_sha256`) beside its name.
- **A donor enters a PON baseline only through a stage its record says ran (#99).** `build-pon
  --from-outputs` read every table it found, and ignored `{stage}_status`: a stage that failed
  left an earlier run's table in the folder, and that table went into the baseline as this
  run's (a donor recorded `gene_fsc=failed` with an old `FSC.gene` entered the gene-FSC
  baseline). A stage's tables are now read only from a donor whose record says it ran. A donor
  whose stage did not run is left out of that stage's baselines alone, and the build log counts
  it with the reason, for example `gene_fsc failed (KeyError)`. A record with no status for a
  stage the build reads is refused: it was written before stage outcomes were recorded. A table
  the donor's run wrote that is absent, has no rows, or lacks the columns its baseline is built
  from refuses the donor, as `validate-output` refuses the table. Before, an empty table or one
  without the columns left the donor out of that one baseline, and only a summary line said so.
  A `--keep-sample-outputs` cache now records what its Region-MDS and on-target motif stages
  did, as `run-all` does, so the rebuild the build prints can read it. A donor whose Region-MDS
  cannot run or fails has an earlier run's Region-MDS tables removed, and the log names the
  failure by its class alone, never its message, which can carry the BAM's path. A donor given
  as a BED brings its extraction's record into the build's folder, without the stages an
  earlier run recorded there, so the in-process build reads its stages as it reads a BAM
  donor's; in a build from BAMs, a donor whose record holds no status for a stage the build
  reads stops the build by name.
- **`build-pon --from-outputs` reads Parquet only, the format `validate-output` judges.**
  A table was read from the first of `.tsv`, `.tsv.gz` and `.parquet` in the folder, so a stray
  or stale TSV beside a Parquet went into the baseline in its place, values the gate never saw.
  A table is now read from its `.parquet` and never from a TSV. A donor folder is one with a
  Parquet record, `{sample}.metadata.parquet`: the marker was `.MDS.gene`, so a donor run without
  the optional Region-MDS stage was refused as a run that never finished.
  > **Behaviour change:** a folder `run-all` wrote as TSV (the command-line default) is refused,
  > naming `--output-format parquet`; Nextflow writes Parquet by default. The in-process build
  > writes its donors' tables as Parquet, so a `--keep-sample-outputs` cache is one
  > `--from-outputs` reads; it wrote TSV. A BED donor's record beside the BED is read in either
  > format, Parquet first. `scripts/build_pon_array.sh` runs run-all with `--output-format
  > parquet`, and takes a donor as finished only by its `.MDS.gene.parquet`: at run-all's default
  > the rebuild it prints refused every donor. Resubmitted over folders an earlier array run
  > wrote as TSV, it reruns each donor, and run-all refuses each as another table format: give it
  > fresh folders.
- **The on-target FSC counts belong to `fsc_ontarget`, and one lookup names each table's
  stage.** run-all wrote `{sample}.fsc_counts.ontarget` and removed it with the on-target FSC
  stage, but no stage declared it, so `validate-output` never looked at it and a reader could
  not tell an earlier run's copy from this run's. It is now one of `fsc_ontarget`'s tables and
  is listed among those with no column rules: absent beside `fsc_ontarget=unavailable` is
  accounted for, present beside it is an earlier run's (`STAGE.UNEXPECTED_TABLE`).
  `contract.stage_of` is the one map from a table to the stage that writes it; the gate's own
  copy of that map is gone.
- **An on-target table is this run's or absent, and `validate-output` says which (#143).** A panel
  run writes an on-target table (and OCF an off-target one) only when it counted some fragment on
  that side of the targets (for OCF, one that overlapped an OCF region there), and nothing removed
  an earlier run's copy, so a rerun into the same folder
  whose fragments reached no target shipped the earlier run's tables as its own, under exit status
  0. Each family of these tables is now a stage in `{sample}.metadata`: `fsc_ontarget`,
  `fsr_ontarget`, `fsd_ontarget`, `ocf_ontarget`, `ocf_offtarget` and `motif_ontarget`.
  `validate-output` reports one present beside a record that says this run wrote none as
  `STAGE.UNEXPECTED_TABLE` (ERROR), and an absent one, still an ERROR, now says why: `no on-target
  fragment of this run was counted` (each feature counts only its own fragments: FSC and FSR in
  their bins, FSD within an arm and in `[65, 400)` bp), or for OCF `no on-target (off-target)
  fragment of this run overlapped an OCF region`.
  The FSC, FSD and OCF writers now remove, after a pass that succeeded, each on-target (and OCF
  off-target) file they would have written and did not, and an earlier run's file that cannot be
  removed fails the run with exit status 1, naming it in the log with any copy removed before
  it (the Rust error now reaches the
  log with its whole context, where it kept only the outermost). run-all and the `fsc`, `fsr`,
  `fsd` and `ocf` tools then remove that table in every format, log one WARNING per call saying
  why it was not written and naming each copy an earlier run left that was removed (the FSC
  and FSD writers name the copies they remove in a WARNING of their own); and they
  record the stage `ran`, `unavailable`, or (run-all with no targets) `not_requested`; an OCF
  pass that leaves nothing for the mover to read records both OCF splits `failed`, not
  `unavailable` with OCF's reason, and removes their earlier copies all the same. A
  single tool records and removes only its own. `fsd` no longer rewrites, in its own format, the
  on-target FSC counts another run left (#110 L014), and its "FSD on-target table not found"
  warning, which named no reason, is replaced by that WARNING (#110 L015). The motif step does
  the same for the on-target `EndMotif`, `BreakPointMotif` and `MDS` tables (`motif_ontarget`),
  in run-all and the `motif` tool, which, like the other tools, now records nothing for a stage
  it was not asked to run (without targets it recorded `mds_z_ontarget` as `not_requested`;
  run-all records it, and `motif_ontarget`, every run), and run-all reuses its cached motif tables only when the
  record and the folder agree: an on-target table beside a record that says the step wrote none
  is another run's, and the step runs again. The record also holds the SHA-256 of the target
  BED's intervals (`target_regions_sha256`), as the one targets reader reads them: sorted, contig
  without `chr`, so the same targets plain or gzipped, reordered, or with or without `chr` give
  one value. A rerun is checked against it as well as against the file name:
  another `targets.bed` under the same name, the way into #143, is refused with the other
  settings, while the same file at another path is accepted. A record from before the field
  that names a target BED cannot show which one split the BED: run-all extracts the BED again,
  so every panel folder written before this release is extracted again on its first run-all
  (one more read of the BAM per sample when a cohort is rerun into its folders), and the tools
  reading the BED, from the folder or from another one, compare the target BED by name with a
  WARNING saying so. All of this holds in
  the folder a run writes. Under Nextflow, run-all publishes into `--outdir` by copying and
  removes nothing there, so a rerun into a used `--outdir` can still leave an earlier run's split
  tables beside the new record; `validate-output` on that folder reports each of them but the
  on-target FSC counts, which no stage declares, as `STAGE.UNEXPECTED_TABLE`.

- **The Nextflow pipeline says when a sample produced nothing, and publishes its cohort report.** A
  sample whose run-all was refused or failed and then ignored, as the institutional profile does
  after its retries, emits no fingerprint, and the cohort check, given only the fingerprints, passed
  on the rest: the run ended with exit status 0 and nothing said the cohort was short. The check is
  now given the samplesheet's samples (`validate-cohort --expect`) and names each one with no
  fingerprint (`EXPECTED.NO_FINGERPRINT`), including one `--strict_validation` failed where a failed
  task is ignored, as the institutional profile does, and one whose run-all finished but whose
  output check did not run. It reports and never fails the run, under `--strict_validation` too: its
  ERROR and WARN findings are printed as `WARN` lines, and the report, never published before
  although the docs listed it, is now in `{outdir}/pipeline_info/cohort.validation.json`. Its own
  failure is retried three times and then ignored in every profile, where under `-profile local` it
  ended the run, and the run says it wrote no report. It now runs with no fingerprints at all, to
  name every sample, and only where run-all writes them: run-all mode with `--output_format parquet`
  or `both`. The `output_format` warning, given before only for `tsv`, now covers every other value,
  which run-all reads as `tsv`, and tool-level mode warns that no cohort check runs. Container runs
  use the last release's image, which lacks the new options, so until the next release the cohort
  task fails there and the run says it wrote no report.

- **A GC factor table, index or GC reference that cannot be written or read fails the
  extraction.** `extract`, run-all's extraction and the PON build's per-donor extraction caught
  every error from the factor-table writer (`write_gc_factor_table`) and from tabix indexing, and
  logged it as a warning. A full disk while a table or the index was written left a rerun that
  exited 0 without them, having removed the earlier run's, under a record saying no table was
  written, so every feature then ran uncorrected. A data folder without the genome's GC reference,
  or with only its unfetched LFS pointer, did the same on every run, and so did one with no entries
  in the fit's length bins: the fit read it, expected nothing and warned that no factor could be
  fitted for the sample, naming the sample and not the reference. A reference with a GC percent
  outside the 0-100 the fit looks up is now refused too, and a length of 1340 bp or more is no
  longer read as a shorter one: both were narrowed to a byte first (356% read as 100%, 1340 bp as
  60 bp). The bundled references hold neither (60-995 bp, 0-100%), so their factors do not
  change. Each now fails the extraction
  (`extract` and run-all exit 1), and the earlier run's files stay byte-identical, as for any
  failure before the move (see the next entry). With `--gc-correct` (the default) the GC reference
  is required, as the blacklist already is, and checked as it is, before the pass over the BAM
  (`require_gc_reference`, which loads it with the fit's own loader,
  `_core.gc.validate_gc_reference`): found only where the factors are fitted, a reference that
  could not be used failed each sample after the whole pass, a parallel `build-pon` every
  donor's, and an LFS pointer as a corrupt Parquet file rather than with `git lfs pull`. Each
  error names the ways out: `KREWLYZER_DATA_DIR`, or `--no-gc-correct` for `extract` and run-all
  (a PON build needs GC correction); a reference that cannot be opened now names them too, where
  it failed in the LFS pointer check with the OS's error alone. A population with no fragments,
  or none that can be fitted,
  still writes no table and warns. The Rust writer's
  error, and the GC reference's, now carry the OS's reason (`No space left on device`) instead of
  only their own context (`Finalizing Parquet file`): it is all the extraction's error says. A
  compressed TSV table (`--compress`) whose gzip trailer could not be written was reported as
  written, cut short, since the trailer was written as the encoder was dropped and its error
  ignored; with `-F both` only the Parquet table is read back, so it was moved in and the run
  exited 0. The trailer is now written, and its error raised, before the table counts. Extraction
  no longer resolves the genome's valid regions, which the fit never read (Rust took the path as a
  reserved argument, now dropped from `_core.gc.compute_and_write_gc_factors`): requiring the GC
  reference would otherwise have required them too. A PON donor whose table cannot be written
  now fails at its extraction, with the cause, before its features are computed; `build-pon`
  stops, or drops it with `--allow-failures`, as it did when such a donor reached the GC gate
  later as having "no off-target GC factor table", which named no cause. A donor whose index
  cannot be written is now stopped or dropped the same way: it was kept, since the PON build
  reads no index. An index pysam cannot build says so, with the BED's name, but not why: pysam
  gives no reason. Held
  by `tests/invariants/test_atomic_extract_outputs.py` (a full disk raised in place of the Rust
  writer for each population, a table the Rust writer itself cannot create, an index pysam itself
  cannot build, a missing GC reference, an LFS pointer, a file the fit cannot read, one with no
  entries and one without read permission in its place, each checked by exit code and every file of the earlier run by SHA-256 through `extract`;
  the real writer and index failures through run-all and the PON build too, the PON build's
  error being the one injected and not a later one, and the GC reference refused before any
  extraction pass on all three), by `tests/invariants/test_extract_record.py` (a data folder without the GC
  reference raises and writes no record) and by
  `gc_correction::tests::a_factor_table_that_cannot_be_written_says_why`,
  `a_gc_reference_that_cannot_be_read_says_why`, `a_gc_reference_with_no_entry_the_fit_can_use_is_refused`,
  `a_gc_reference_with_a_gc_percent_outside_0_to_100_is_refused`
  and `a_table_cut_short_by_a_full_disk_is_an_error`.
  Nine tests, and the modules `test_rerun_reads_this_run.py` and
  `test_pon_cache_is_reaggregatable.py`, extract with GC correction on and are now marked
  `requires_data`: without the bundled data, or with only its LFS pointers, they ran uncorrected,
  and they would now fail at the GC reference.
- **A failed `extract` rerun replaces nothing.** Rerun into a folder an earlier run wrote,
  extraction removed that run's GC factor tables before the engine read anything, so a rerun that
  then failed (a BAM damaged mid-file, a full disk, any error after the up-front BAM check) exited 1
  and left the earlier BED, index and record without their tables. The record still said a table was
  written, so run-all over the folder reused the BED and ran every stage uncorrected, with only a
  warning (`gc_correction_computed=True` beside `gc_correction_applied_offtarget=False`). A failure
  while the engine wrote truncated the earlier BED under its record, and one after it (an interrupt
  while fitting, a full disk while writing the record) left the new BED under the earlier record.
  The BED, its index, the factor tables and the record are now written into a hidden folder inside
  the output folder (`.{sample}.extracting.*`) and moved in only once all are written, so a rerun
  that fails before then leaves the earlier set byte-identical; a factor table or index that cannot
  be written is such a failure (see the entry above). The earlier record is
  removed before anything moves and the new one moved in last, so a record is in the folder only
  once every other file of its run is. If a move itself fails, or is interrupted, the folder holds
  no record and the error says to run again into a fresh output folder; with `--output-format both`,
  a move failing between the record's two copies leaves the new set whole, and the error names the
  copy that is in; if a copy of the earlier record cannot be removed, nothing has moved, and the
  error names the copies left. A successful rerun still replaces every file, and removes the earlier
  tables whether or not it fitted its own. The earlier BED stays until
  the new one moves in, so the folder needs room for both. The hidden folder is removed however the
  run fails, unless the process is ended by a signal (a scheduler's time limit or cancellation,
  `kill`): then it is left behind, a BED among what it holds, and nothing reads it; the next
  extraction of the sample into the folder names it in a warning, and it can be deleted once none is
  running. run-all's re-extraction and the PON build's per-donor extraction take the same path
  (`sample_processor.extract_to_folder`). Extraction no longer writes through a link, so the refusal
  of a link where it writes now gives the reason that holds: every check reads the link as the
  folder's own, and the record is stamped through it. Held by
  `tests/invariants/test_atomic_extract_outputs.py`, which compares every file by SHA-256 after a
  rerun fails through `extract` at five points (before the BED is written, while it is, an interrupt
  after it, an interrupt after a table, while the record is written), and through run-all and the
  PON build while the BED is written, checking each failure was reached; it also fails or interrupts
  the move itself, and checks a successful re-extraction by each of the three replaces every file.
- **A region BED that cannot be read to its end is an error naming it, not a shorter region
  set.** Extract's target and blacklist loader and region entropy's target loader skipped a BED
  they could not open, and stopped without a word at the first line they could not read (a gzip
  or BGZF file cut short, a line that is not UTF-8), keeping the regions before it. A target BED
  read short put on-target fragments off-target, in extract's GC observations and in every
  TFBS/ATAC on- and off-target table; one that could not be opened turned extract's panel mode
  off and left region entropy's on with no targets at all. A blacklist read short left in the
  fragments it should have removed. Each now stops the command before any work, with the file's name
  and the cause (`ValueError`, exit 1). The
  TFBS/ATAC region BED already stopped at a read error, but its message (`unexpected end of file`) did not say
  which file; it now does. A valid BED loads the same regions as before, plain, gzip or BGZF; an
  empty plain file and `/dev/null` still exclude nothing, but a zero-byte file named `.gz` is not
  gzip and is now refused. Held by `cargo test --lib -- region_file region_entropy` over six
  damaged copies of a 20,000-region BED (missing, zero bytes, gzip cut mid-stream and inside its
  trailer, BGZF cut mid-block, a line that is not UTF-8), which the old loaders read as 0, 0,
  9,938, 20,000, 9,826 and 10,555 regions; and in Python by `tests/test_asset_resolution.py` and
  `tests/invariants/test_region_bed_reads.py`. A BGZF file
  cut exactly at a block boundary is refused by the check of its end-of-file marker (above).
- **A GC factor table in several gzip members loads every row.** `CorrectionFactors::load_tsv`
  read a `.tsv.gz` with flate2's `GzDecoder`, which ends quietly after the first gzip member. krewlyzer's own writer (`write_tsv`) writes one member, so
  no table it wrote was read short. But a table recompressed with `bgzip` is still a valid `.gz`,
  and Python's `read_table` reads all of it, while the Rust loader read its first ~64 KiB of
  rows: 2,882 of 6,868 in the test. `get_factor` returns 1.0 for a bin it does not have, so the
  rest went uncorrected without a message. It now uses `MultiGzDecoder`, as `bed::get_reader` and
  mFSD's reader do; a single-member table reads the same. A table cut short failed before and
  still does with the new decoder; every caller already put the table's path in the message, and
  `load_tsv`'s own error now names it too. Held by `load_tsv_reads_every_gzip_member` and
  `load_tsv_names_a_truncated_table`.
- **`build-pon --from-outputs` refuses a donor with a table it cannot read, instead of leaving
  that table out.** A table that existed but did not read (a damaged gzip, a Parquet damaged past
  its footer, a record that is not text) was dropped only by the input that read it, and the donor
  went into the rest: the cohort digest, `n_samples` and the baselines disagreed on which donors
  were in the model. Each input dropped it its own way:
  - The GC records, FSD frames, OCF, motif, TFBS/ATAC and FSC inputs dropped it with a warning. An
    unreadable `.fsc_counts` left the donor out of `n_samples` and in the digest.
  - The FSD and MDS.gene baselines were fitted from the tables that read, and named the others only
    when none did. The MDS.exon baseline left one out with a warning, and the WPS background
    baseline at DEBUG.
  - A WPS table damaged past its footer reached the Rust WPS reader, which retried it without end,
    so the build never finished.
  - An MDS table that could not be read was recomputed from EndMotif, as an absent one is.
  - A record (`{sample}.metadata`) that could not be read was taken for no record. The donor was
    refused as written before the GC-lookup fix, and its blacklist and read filters as not
    recorded, which sends its owner to re-run a sound extraction. A BED donor's record was read
    the same way.

  `collect` now reads whole every table a donor's baselines take, before any setup. A donor with
  one it cannot read is refused whole, as `{file}: cannot be read ({error class})`: the file's
  name and the error's class (`zlib.error`, `pyarrow.lib.ArrowInvalid`), never the error's message,
  which can carry the sample folder's path. It is refused with the incomplete donors: the build
  stops, or with `--allow-failures` builds without it, and it is then in no part of the model. Nor
  has it a say in the blacklist: without `-x` the donors must agree on one, and they are now
  compared after these refusals. A damaged donor extracted with another blacklist stopped the build
  as two blacklists, even with `--allow-failures`, while the donors left agreed. The tables the
  build passes on by path (WPS, panel WPS, WPS background, MDS.gene, MDS.exon) are now read once
  more, in Python, and every donor is read before setup rather than after it.

  The FSD, MDS.gene, MDS.exon and WPS background baseline builders, which the in-process build
  shares, raise `UnreadableTableError` on a table they cannot read rather than fit the rest, and
  the build stops. That includes a plain `.tsv` handed to Rust, which was passed on unread and
  skipped at INFO. The Region-MDS baselines drop their block with a warning on any other failure,
  and dropped it for this one too, so the build succeeded without gene- or exon-level MDS; it now
  stops. `--from-outputs` refuses such a donor before then. The in-process build has no such
  screen: one of its own tables those builders cannot read now stops it after extraction, with or
  without `--allow-failures`, where before that donor was left out of that baseline. The WPS
  background builder now reads its table by extension, as `collect` does: it
  read every one as Parquet, so a `.tsv` or `.tsv.gz` that `collect` had read would have stopped
  the build as unreadable. krewlyzer writes that table only as Parquet.

  Each table is read from exactly the file the build resolves for it: the first of `.tsv`,
  `.tsv.gz` and `.parquet` in the folder. That is the file each baseline is built from and the
  file a refusal names. The reader was documented as Parquet-first, but it took the Parquet only
  beside a bare `.tsv`, so in a folder written with `--output-format both` and no `--compress`
  Python read the Parquet while Rust read the TSV. Every other layout reads the same file as
  before: TSV only, `.tsv.gz`, and Parquet only (the Nextflow default). In a synthetic `both`
  folder every table's TSV and Parquet held the same numbers. The record's empty fields read as
  missing from the TSV, as in any TSV folder.

  Not changed: the screen reads a donor's on-target tables whatever the build's mode, so a WGS build from panel outputs refuses a donor with an on-target table it
  cannot read, though none of its baselines takes one. Tests:
  `tests/unit/test_build_pon_from_outputs.py` (every screened table, in both layouts, each builder
  through the build's own calls, and the blacklist compared after the refusals),
  `tests/unit/test_rust_readers_take_plain_tsv.py` and
  `tests/invariants/test_pon_bed_donor_gc_record.py`.

- **A `build-pon` that failed while building the model left its temporary folder behind.**
  Extraction ran under a cleanup that removed the build's `pon_build_*` folder (in `--temp-dir`,
  or the system's temporary directory) on any error, and the model build after it ran under none.
  So a build that stopped there, on a table a baseline could not read or a model it could not
  save, left the folder with every donor's extracted outputs in it. `--from-outputs` makes the
  folder too, and left it the same way. The cleanup now covers the model build as well. A
  `--keep-sample-outputs` folder is still kept, and a failed model build now says so, as a failed
  extraction did. Not changed: an interrupted build (Ctrl-C, or a job its scheduler ends) still
  leaves the folder. Tests: `tests/invariants/test_pon_build_temp_folder.py` (in-process, with and
  without `--keep-sample-outputs`) and `tests/unit/test_build_pon_from_outputs.py`
  (`--from-outputs`).

- **On Nextflow 26.04, a boolean given on the command line as `false` was read as true.**
  26.04's parser, its default, passes a command-line value as text unless the script types the
  param, and the text `"false"` is true and is not `== false`. Every boolean the pipeline reads
  came out wrong, with exit 0: twelve turned on (`--skip_pon`, `--skip_target_regions`,
  `--require_proper_pair`, `--no_tfbs`, `--no_atac`, `--disable_e1_aggregation`,
  `--region_mds_e1_only`, `--verbose`, `--silent`, `--strict_validation`, `--compress_tsv`, and
  `--help`, which printed the help and ran nothing) and five stayed on (`--use_runall`,
  `--gc_correct`, `--skip_duplicates`, `--duplex`, `--generate_json`). `true`, the defaults and
  a `-params-file` were right. `main.nf` now types every boolean, so `false` is false. Any other
  value (`no`, `1`) stops the run at launch, on the command line or in a `-params-file`, except
  an empty one, which Nextflow reads as true, as it does a bare `--skip_pon`, and an unquoted
  `no` or `yes` in a YAML params file, which YAML itself reads as false or true; on 25.10 `no`
  was read as true. A param the pipeline does not declare stops the run instead of being ignored,
  on the command line or in a `-params-file`: a misspelling, `--skip-pon`, or a key a params
  file kept from another pipeline. The institutional profile's `--isolated` and `--preemptable`
  are typed as well: its queue closure read `--isolated false` as true and chose the isolated
  queue. Runs made on Nextflow 26.04 with a boolean given as `false` on the command line used
  the other value; `nextflow log` in the launch folder lists each run's command line. Rerun
  those samples into a fresh `--outdir`: a rerun into the same one leaves whatever the first
  run wrote and the rerun does not. Runs on 25.10 or earlier, and runs given their booleans in a
  `-params-file`, are not affected (`tests/nextflow_stub/test_boolean_params.py`, local).
- **On Nextflow 26.04, a number given on the command line reached the pipeline as text.** The
  modules pass `--mapq`, `--minlen`, `--maxlen` and `--min-baseq` only when
  the value differs from the default, and text never equals a number, so `--mapq 20` put
  `--mapq 20` on every task, which changed nothing. A value that is not a whole number
  (`--mapq lots`, `--minlen 20.5`) was passed to every task, and each tool refused it (exit 2)
  after the launch. `main.nf` now types the seven number params, so such a value stops the run
  at launch, as an empty value or a bare `--mapq` does; for `--queue_size` the message is the
  config's, `Unable to parse config file`, which does not name it. `nextflow_schema.json` now
  lists `min_baseq`, `queue_size` and `validate_min_samples`. Runs on 25.10, and numbers given
  in a `-params-file`, are not affected.
- **On Nextflow 26.04, `--queue_size` on the command line stopped the launch**, before any
  task: "Unknown method invocation `intdiv` on String type". `scripts/run_krewlyzer_iris.sh`
  passes `--queue_size 200`. FILTER_MAF caps itself at half of it, in a directive its module
  evaluated when the module was included, where 26.04 still has a command-line value as text.
  The cap is now set in `nextflow.config`, which reads the value as a number. It is read as that
  file is parsed, so it follows `--queue_size` given on the command line or in a
  `-params-file`, and no longer one set in a `-c` config. 25.10 converted the value first and
  was not affected (`tests/unit/test_nextflow_directives.py`).
- **Label columns are read back as text, so no table fails to write for what its names look
  like.** Every table krewlyzer converts or aggregates was read back with pandas' type inference,
  which types a column by its contents and, in its C parser, separately for each chunk of tens of
  thousands of rows. A column of names that looked like numbers went wrong three ways:
  - *A crash.* Numbered chromosomes filling one chunk and `X` in the next came back as a mix of int
    and str, and pyarrow refused it (`Could not convert '21' with type str`). This hit `region-mds`
    on the default WGS gene BED (210k exons; Rust strips `chr`, so it happened with either naming)
    or any `--gene-bed` past one chunk; `FSC.regions` on a gene BED of bare chromosome names past
    one chunk (FSC keeps the BED's names; the bundled WGS gene BED is `chr`-prefixed, and the panel
    gene BEDs, on bare names, fit in one chunk); and `mfsd --output-distributions` for a MAF on bare
    chromosome names. run-all runs Region-MDS only with an assay, whose tables fit in one chunk, so
    no run-all sample recorded `region_mds_status=failed` from this.
  - *A schema that followed the data.* A smaller table on numbered chromosomes wrote `chrom` as
    `int64`, beside a string wherever an X row was present; the same for numeric gene
    identifiers, tissue or TF labels, and sample names.
  - *Changed values.* A gene called `01017` was read as 1017. Its gene z-score, keyed on text,
    then matched no PON baseline, and `build-pon --from-outputs` failed to save the model once
    one column held both forms (`Could not convert '7157' with type str`).

  `read_exact_table` and `read_table` now return the columns in `output_utils.LABEL_COLUMNS`
  (`chrom`, `gene`, `name`, `label`, `tissue`, `Sample`, `strand` and the other names) from a TSV as
  text. A Parquet an earlier version wrote with names as numbers is refused
  (`NamesStoredAsNumbersError`), with a message to re-run run-all for that sample: its leading zeros
  are already gone, so `01017` would come back as `1017`. `build-pon --from-outputs` checks the
  Parquet of every table it reads from a donor folder for this before it reads any table, lists each
  folder holding one, or a Parquet whose schema or name columns it cannot read, by file, and stops
  unless `--allow-failures` is given; before, one such table dropped the whole region-MDS baseline
  from the PON and the build still succeeded. A table no baseline reads (mFSD, UXM) is not checked,
  nor is the `.tsv.gz` the build reads in place of a Parquet in a run-all folder. A Parquet damaged
  only in columns the check does not read passes it, and reading the whole table refuses its donor
  (the entry above). A PON an older krewlyzer wrote with names as numbers is
  refused by every reader, with "rebuild it with `build-pon`": the run's PON loader, so the run
  stops before any work, `validate-pon` (`PON.NAMES_AS_NUMBERS`) and `stamp-pon`. A sample's names,
  read as text, would match none of its keys, and its FSC and Region-MDS gene z-scores would come
  out missing. Every TSV read goes through them: FSC counts, genes and regions, mFSD distributions,
  MDS, OCF, TFBS/ATAC and region entropy, Region-MDS, and the PON build, whose aggregation loop read
  nine tables with bare `pd.read_csv` and now uses `read_exact_table`. Parquet that Rust writes
  directly (WPS) is read as it is; its name columns are text already.
  `tests/unit/test_label_columns_read_as_text.py` fails on any new `read_csv`, or pandas'
  `read_table`, outside `output_utils`, however it is imported.
  Every table is now written with its name columns as text, an empty one included, which
  pyarrow stored as an untyped or numeric column; an empty one of a nullable type (`Int64`,
  `boolean`, `Float64`) reads back too. A name column holding numbers stops the
  write with `NamesStoredAsNumbersError`, and nothing is written.
  A name spelled `NA`, `None`, `null` or `nan` was read as a missing value, so a gene or TF of
  that name lost its name; in a name column only an empty field is missing now, and every other
  column keeps pandas' default list.
  The PON's `arm` (its FSD region key) is now a name column; `gene_id` is not, since no table
  krewlyzer writes has it. A test holds the list to the output contract: every column the
  contract declares as text is a name column. `validate-output` checks every name column a table
  has, not only the ones the contract declares (an undeclared `chrom` stored as numbers passed),
  and its `WRONG_KIND` finding for one now says to re-run run-all for that sample.
  `describe-output` and `report` no longer stop with a traceback on an older table that stores names
  as numbers: both list it under Absent with the reason, not as a table that was not produced,
  `report` draws no chart from it, and the verdict marks the axis that needs it not assessable, with
  the same reason. No other table stands in for it: an off-target OCF table that cannot be read
  leaves Tissue shedding not assessable, where the on-target table was read in its place under the
  same label, and with the sample's record unreadable the GC curve is not drawn as the weight
  applied. Nor is it reported as an input the run lacked: `report`'s console and run facts say an
  mFSD or UXM table could not be read, where they said it "needs a variant list". Whether a PON was
  used now comes from the sample's record (`pon_applied`), as `validate-output` reads it. The page
  guessed from columns, so one unreadable table made it "unknown" for a sample recorded as unscored,
  and a table `motif --skip-pon` rewrote without `mds_z` made it "none", with a remedy of re-running
  with `--pon-model`, in a sample recorded as scored. That table is now named, with the column it
  lacks, by `validate-output`'s own rule, and the page points to `validate-output`, which fails the
  sample for it. Without a record it can read, the page still goes by columns: when no table read
  shows a PON column but one that would could not be read, it says whether one was used cannot be
  told, where it said none was. A reason carrying an exception's own text is printed as written. A
  `.metadata.parquet` refused this way is still the completion marker, as it is downstream, so
  neither says the sample has none. A table that cannot be read at all (a zero-byte or truncated
  Parquet) is named the same way, with the error; before, it stopped `describe-output`, `report` and
  the verdict with a traceback that named no file. That error reaches the HTML page of
  `describe-output -o page.html` as written: pyarrow names a zero-byte file's source `'<Buffer>'`,
  which the page passed through as a tag, so the browser dropped it.
- **`pre-push` no longer refuses every push from Linux.** The commit-message scan made its
  temp file with `mktemp -t krewlyzer-commit-msgs`, which BSD `mktemp` (macOS) takes as a
  prefix and GNU `mktemp` refuses for having no X's. Under `set -e` the hook stopped there,
  after the diff scan and before the message scan and the hand-off to git-lfs, and refused the
  push with only `mktemp: too few X's in template`. It failed closed, so nothing went out
  unscanned, but a hook that refuses every push is one people skip with `--no-verify`, which
  skips the PHI scan as well. The template is now
  `${TMPDIR:-/tmp}/krewlyzer-commit-msgs.XXXXXX`, which both accept. Held by
  `tests/unit/test_pre_push_hook.py`, which pushes through the hook with stubbed `gitleaks`
  and `git-lfs`, under the system `mktemp` and under one that applies GNU's rule, and checks
  that the message scan runs and that a flagged message still blocks the push.
- **`pre-push` keeps its diff-scan report private, and removes it when the hook ends.** The
  report went to `/tmp/.krewlyzer-gitleaks.<pid>`, a name another user on a shared machine could
  create first, and a push interrupted during the scan left it behind. It is now made by
  `mktemp` under `$TMPDIR` (`/tmp` when that is unset), readable by its owner only. One exit
  trap, set before either temp file is made, removes the report and the message file after a
  push, a refusal, a scanner failure, or an interrupt (INT, HUP or TERM); a SIGKILL cannot be
  trapped and leaves them behind. The same test checks that during the scan the report is under
  `$TMPDIR` and readable by its owner only, and that nothing is left there after a push that
  goes through, one refused by either scan, one where the scanner fails, and one killed during
  the scan. Each case also checks how the hook ended, so a hook that stops early cannot pass.
- **An empty or cut-short reference FASTA is an error, not a segfault; an empty or truncated
  BAM is refused before anything is written, and a damaged one fails instead of losing reads.**
  A zero-byte reference killed `extract_sample`, and with it extract, motif and run-all, with
  exit 139: rust-htslib's `faidx::Reader::from_path` returns `Ok` around the NULL htslib gives
  for a FASTA it cannot index, and the first call on it dereferenced that. Its `fetch_seq` wraps
  htslib's NULL the same way, so a FASTA cut short beside the `.fai` made when it was whole
  crashed at the first fetch past the cut. Its `bam::IndexedReader` opens a BAM whose header
  htslib cannot read with a NULL header, which panicked. And a BAM cut short (no BGZF
  end-of-file marker, which htslib only warns about) was read up to the cut by extract, motif,
  run-all, mfsd and region-mds, which exited 0 with part of the sample featurised as the whole;
  uxm failed only on a marker past the cut. Every BAM and FASTA open in the Rust core now goes
  through `rust/src/inputs.rs`, which refuses a file that is empty, that htslib cannot read or
  index, whose header cannot be read, a BAM with no end-of-file marker, or a FASTA whose last
  indexed base cannot be read, naming the file and the reason. Its `Reference` replaces
  rust-htslib's FASTA reader, and its fetch returns htslib's NULL as an error (a test there
  fails on a raw `from_path`, or on rust-htslib's `faidx`, anywhere else). extract, motif,
  run-all, mfsd, uxm and region-mds, and `extract_sample`, run the same check through
  `_core.check_bam` before they write their outputs; an empty BAM was an error before, but only
  "unable to open", after the output folder was made. run-all's `--mfsd-bam` and
  `--bisulfite-bam` fail their own stage, recorded as `failed`, and build-pon fails the donor.
  A BAM that is whole but has a block htslib cannot decode passes that check; extract, motif,
  run-all, `extract_sample` and region-mds skipped the reads they could not decode and exited 0,
  and now fail naming the BAM and the region (`tests/integration/test_unreadable_inputs.py`).
  Outputs an earlier version wrote from a cut-short or damaged BAM hold part of the sample, and
  run-all reuses its cached `.bed.gz` in the same folder: rerun such a sample into a new folder.
- **`krewlyzer mfsd --no-skip-duplicates` keeps duplicates.**
  The Rust mFSD reader dropped reads flagged duplicate (0x400) whatever `--skip-duplicates` said,
  and `mfsd_stage` never passed the flag on, so `--no-skip-duplicates` changed nothing, in `mfsd`
  and in run-all, whose extraction kept them. The flag now reaches the reader
  (`calculate_mfsd(skip_duplicates=)`, default true, so default output is unchanged) and `mfsd`
  compares it with the record's `filters_skip_duplicates`, as it does mapq and the length range.
  Consensus BAMs (duplex ACCESS) are not marked by MarkDuplicates, so for them nothing changes;
  a MarkDuplicates-marked BAM run with `--no-skip-duplicates` now counts its duplicates in mFSD.
  Outputs made that way before this release hold mFSD tables that dropped the duplicates
  extraction kept, and nothing marks them: rerun mFSD for them.
- **A truncated `.tsv.gz` is an error, not a shorter table.** `read_table`'s recovery path for
  files written by <= 0.8.3 with `--compress` (a gzip member followed by a plain-text `#` footer,
  added in 0.9.0) kept whatever zlib had decompressed when the bytes ran out. A file cut short by
  a full disk or a killed run therefore came back as part of its table, with a warning that a
  footer had been skipped. Every `read_table` caller that reached such a file took the partial
  table: the run's `features.json`, and `build-pon --from-outputs`, where the donor entered the
  baseline with part of its table. (`read_exact_table` has no recovery path and already raised.)
  Recovery now takes only the 0.8.3 shape: a complete first member (zlib has read and checked its
  CRC32 and length), then `#` lines and nothing else, which is all that 0.8.3 appended. A file
  that fails either check raises an error naming it: `EOFError` when the member is cut short,
  and `BadGzipFile` when anything else follows it (a second member cut short, a row appended as
  text), with pandas' own error kept as its context. Other damage (a bad CRC, corrupt data, an
  empty file) raises pandas' error, naming the file (next entry). `build-pon --from-outputs`
  refuses the donor holding such a table instead of using part of it (the unreadable-table entry
  above). Files from 0.8.3 still read (`tests/unit/test_read_table_comments.py`).
- **A `.tsv` or `.tsv.gz` that cannot be read names the file.** pandas, gzip and zlib say what is
  wrong with the bytes and never which file holds them, so a run that met a damaged table
  stopped with `CRC check failed`, `Error -3 while decompressing data`, `No columns to parse from
  file` or a `UnicodeDecodeError`, and nothing to say which of its tables it was.
  `read_table` and `read_exact_table` now put the file's name in the message. The exception type
  is unchanged, because callers catch by it: `BadGzipFile` for a bad CRC, `zlib.error` for corrupt
  data, `EmptyDataError` for an empty file, `EOFError` for a truncated one (which
  `read_exact_table` raised unnamed), `UnicodeDecodeError` for text that is not UTF-8. pandas'
  error is kept as its `__cause__`. An error that already names the file, such as the
  truncated-gzip one above, is raised as it was. Parquet reads are not covered: a corrupt Parquet
  still raises pyarrow's error without the file's name
  (`tests/unit/test_table_failures_name_the_file.py`).
- **The EndMotif1mer writer says when it cannot append its metric footer.** It writes the table,
  then appends the `#` lines (`c_fraction`, `entropy`, `c_bias`, `sample`); under `--compress`
  they go in a second gzip member. A failed append was logged at DEBUG and the run went on. Under
  `--compress` an append cut short (a full disk) can leave a partial member after the table,
  which `read_table` refuses (above), and the writer cannot tell how much reached the disk: it
  now raises an error of the same type, naming the table, with the original as its `__cause__`.
  A plain `.tsv` still reads after a partial footer, because `#` lines are comments and callers
  take the metrics from the writer's return value, so there the failure is a WARNING naming the
  table and the run goes on.
- **`--gc_correct false` turns GC correction off for the whole sample, in both Nextflow modes.**
  In tool-level mode (`--use_runall false`) only `fsc`, `fsr`, `ocf` and `wps` were passed
  `--no-gc-correct`: `extract` still fitted its factor tables, so `fsd` and `region-entropy` stayed
  corrected and one sample's tables mixed the two. In run-all mode the parameter was ignored:
  `krewlyzer run-all` had no such option. `run-all` now takes `--gc-correct/--no-gc-correct`,
  threaded to extraction (no factor table is fitted) and to every stage of `run_features`, whose
  tables mFSD takes; a BED run-all reuses keeps the factor tables an earlier run fitted beside it,
  and none of them is used. The other way, run-all with correction on extracts the BED again when
  it was extracted without correction (the record says extraction wrote no factor table, and its
  last run had correction off): reused, it had no table, and every stage ran uncorrected. A BED
  that keeps an earlier corrected run's tables is reused. The run-all module and every tool-level module whose tool takes the
  option pass it, under one condition. Measured on a synthetic sample large enough to fit factors
  (`GC_FIT`), the switch now changes every GC-weighted table in both modes, and with it off
  tool-level tables equal run-all's. The `WPS_background` table does not move: its consumer takes
  no factor table.
- **`--no-gc-correct` with a PON is refused before any work.** Every PON baseline is fitted to
  GC-corrected donors (`require_gc_for_pon`), so uncorrected FSC, FSR, FSD, WPS, OCF, TFBS or ATAC
  z-scored against one carried the sample's GC bias as signal, under `pon_applied=True`. The
  single tools allowed it before; run-all, by ignoring the setting, never reached it, and would
  now. Run-all, the `run_features` tools and `region-entropy` refuse it
  (`pon_integration.refuse_uncorrected_scoring`) and name `--skip-pon`, which writes the features
  unscored; under run-all nothing is scored then. The single `motif` and `region-mds` tools take
  no GC option and write nothing GC-weighted, so over an uncorrected folder they still z-score
  against a PON. In
  Nextflow, `--gc_correct false` without `--skip_pon` stops the pipeline at launch (`main.nf`),
  for a run with no PON too: an assay loads its bundled PON unasked, and refused per sample, the
  retry-then-ignore strategy turned it into a run that finished with no samples.
- **The flag-parity check between the tool-level modules and run-all's runs both ways.**
  `tests/unit/test_tool_level_modules.py` held only that each flag run-all's module passes, a tool
  module passes too; a flag only tool modules passed, as `--no-gc-correct` was, went unseen. Every
  flag a tool module passes must now be passed by run-all's module under the same condition (under
  run-all's spelling where it differs: `--debug` for `--verbose`, `--wps-background` for
  `--background`), or be listed with its reason, and every flag a module passes must be an option
  of its tool.
- **A blacklist that was asked for and is not there is an error on every path, not "none
  applied".** `extract_sample` applied `exclude_regions` only when the file existed: a path that
  did not was run as no blacklist -- every blacklisted fragment kept, `filters_blacklist_sha256`
  recorded empty, exit 0. `extract`, `run-all` and `motif` refuse a missing file before they get
  there (`resolve_exclude_regions`), but `process_sample`, the path `build-pon` takes, and any
  direct caller passed the path straight through. The rule now lives in one place,
  `asset_resolution.read_blacklist` (a regular file, or `/dev/null` to exclude nothing, and not a
  Git LFS pointer: a directory crashed with `IsADirectoryError`, a pipe was drained by the
  record's digest before the filter read it, and `/dev/zero` read without end), applied to the
  file given and to the genome's bundled one, whose own checks passed a directory. Extraction
  takes the blacklist that was read, never a path. `None` is still a run with no blacklist,
  recorded as such.
- **`build-pon` extracts its donors with the blacklist `run-all` scores samples with.** It never
  set one: every PON built from BAMs was fitted on donors with blacklisted fragments kept, while
  `run-all` drops them from every sample it scores against that PON. `build-pon` now takes
  `-x/--exclude-regions` and resolves the blacklist by run-all's rule -- the file given, else the
  genome's bundled one, else an error; an empty file excludes nothing. A donor given as a BED.gz
  is not extracted, so that blacklist never reaches it: it is held instead to the record its
  extraction wrote beside it (`{sample}.metadata.*`), and refused if the record is missing, says
  no blacklist was applied, or names another, as `--from-outputs` refuses a donor folder. A
  cohort of BAM donors and BEDs extracted without a blacklist made one PON and exited 0.
  **Rebuild a PON to get this:** one built before it measures donors with blacklisted regions
  included. Held by `tests/invariants/test_missing_blacklist.py` and
  `test_missing_bundled_assets.py`.
- **`scripts/build_pon.sh` refuses an install without the blacklist fixes.** Its only check was
  that `validate-pon` exists, which an install from before them passes: it then extracts every
  donor with no blacklist and exits 0. The script now also runs `scripts/check_pon_env.py`,
  which gains two probes: a blacklist line that cannot be read is refused, and `build-pon`
  resolves a blacklist for its donors. On code from before this release both fail and the build stops
  (exit 3) before reading a donor. The script finds the probes in the checkout it was submitted
  from, or in `KREWLYZER_REPO`.
- **`build-pon --from-outputs` refuses donors whose blacklist is not the PON's.** It read no
  record of the blacklist, so donors run with none applied, or with different ones, made a PON
  and exited 0 -- the cheap rebuild of a PON fitted with blacklisted fragments kept. Each donor's
  record must now name the blacklist its extraction applied (`filters_blacklist_sha256`): a donor
  with none applied, or whose record does not say, is refused like an incomplete one. The donors
  must agree, and if they name more than one blacklist the build stops, `--allow-failures` or
  not, since which one the PON is for is not the build's to guess. `-x`, which `--from-outputs`
  ignored, now names it: a donor extracted with another is refused. Held by
  `tests/unit/test_build_pon_from_outputs.py`.
- **`build-pon` holds every donor it does not extract to its own read filters.** It extracts its
  BAM donors with its mapq, length range, duplicate filter and `--require-proper-pair`, and
  compared none of them with a donor read elsewhere: a BED.gz extracted with `--minlen 150`, or a
  `--from-outputs` folder run with `--mapq 30`, entered a PON whose BAM donors were read with the
  build's, and the build exited 0. A BED from `extract`'s defaults was one: `extract` and
  `run-all` require proper pairs by default, `build-pon` does not. Each such donor is now held to
  the build's filters by the record its extraction wrote (`filters_*`), as to its blacklist,
  through one rule for both routes (`from_outputs.filters_reason`): a donor read with others, or
  whose record does not name every one, is refused by name. The build stops, or with
  `--allow-failures` builds without it, and the model's `n_samples` counts only the donors it was
  built from. `--from-outputs` donors therefore also agree with each other. A donor that differs in
  proper pairs alone is told the setting of the build that takes it as it was read (re-extracting
  takes hours, and for a cohort `run-all` read with its defaults points the wrong way); the
  `--from-outputs` example in the README, `docs/reference/pon-models.md` and
  `scripts/build_pon_array.sh` now pass `--require-proper-pair` for such a cohort. A
  `--from-outputs` build with `--allow-failures` that refuses every donor says none is left, not
  that none was found. The rebuild command a kept cache prints now carries `--require-proper-pair`
  when the build used it; without it, that rebuild would refuse every donor. Held by
  `tests/invariants/test_pon_donor_filters.py` and `tests/unit/test_build_pon_from_outputs.py`.
- **`build-pon` holds a BED donor to its GC record, as `--from-outputs` holds a donor folder.**
  A BED donor was judged only by whether a GC factor table was found beside it once its features
  were being computed, so a feature step's refit there (recorded as `recomputed`), beside a record
  that did not say extraction wrote none, was taken for extraction's. The record beside each BED
  is now judged by the function `--from-outputs` uses (`from_outputs.gc_reason`), before any
  donor is read: a BED whose record says no table was fitted, names a table extraction did not
  write, or was written before the record named them, is refused by name. Held by
  `tests/invariants/test_pon_bed_donor_gc_record.py`.
- **`build-pon` reads a linked BED donor's record where it reads its fragments.** The record a BED
  donor is judged by was looked for beside the path given, while the build reads the BED, and finds
  its GC factor tables, at the end of a link (`output_provenance.bed_as_extracted`). A link to a
  BED beside its record was refused as having no record of its blacklist, and a link from a
  folder whose own record names the build's filters to another extraction's BED, read with
  `--minlen 150`, was taken. The record is now read beside the BED as the build places it. Held by
  `tests/invariants/test_pon_donor_filters.py`.
- **`validate-output`'s sum checks judge each table at its writer's precision, plus float
  error.** Each check took the precision from the values it was judging, which failed both ways.
  A motif frequency under 1e-4 reads back as `4e-05`, so an EndMotif table was held to 8 decimals
  rather than the 6 it is written at, and a correct one could fail. Round values gave 0 decimals,
  so an all-zero EndMotif or 1-mer table passed, and so did an FSC row without GC weights that was
  missing a whole fragment. The precision is now the writer's, named once: `MOTIF_DECIMALS` in
  `motif_processor`, and `FSC_RATIO_DECIMALS`, pinned to `fsc.rs`'s gene and region format strings
  in `claims.py`. Every bound also allows one ulp per term for reading the text back: six FSC
  ratios each rounded half a unit up sum to exactly the bound, and 9 of 18,199 real
  `FSC.regions` tables failed by float noise. An FSC row, whose counts are now written exactly
  (see *Changed*), must match its `total` to float error. An FSC table written with GC correction
  before that change, panel or whole-genome, fails this, because its counts were rounded per bin:
  rerun FSC before validating it. The finding says so, naming krewlyzer 0.9.2 or earlier.

- **`features.json` writes a value that was not measured as `null`.** Python's `json` wrote a
  NaN or infinite value as the bare token `NaN` or `Infinity`, which is not JSON: a strict parser
  (JavaScript's, Go's, jq) rejects the whole file. UXM writes NaN for every marker no read covers,
  so a run with a bisulfite BAM put thousands of them in the file. Every value is now converted
  before the text is built, and a value JSON cannot hold stops the write before the file is opened
  (`tests/invariants/test_features_json.py`).
- **UXM fails instead of writing a table that counts nothing.** It opened the BAM once per
  marker, and when that failed (no index, or not a BAM) it wrote every row as `0 0 0` with the
  error as a fifth field and exited 0. A marker contig spelt differently from the BAM's (`chr1`
  against `1`), a failed fetch, and a BAM with no Bismark methylation string (`XM:Z`) also gave
  `0 0 0`, with no message; a read that failed was skipped; and a marker line it could not parse
  was skipped or read as position 0. It now opens the BAM and its index before reading any
  marker, then again for each parallel batch of markers; finds each marker's contig under either
  spelling; stops on a fetch or read error, or on a malformed marker line, naming it; and refuses
  a run in which no marker has a classified read, saying whether no read passed the filters, the
  reads carry no `XM:Z` string (bwa's and bowtie2's `XM:i` is a mismatch count, not one), or none
  had enough CpG calls. It raises `OSError` or `ValueError` and
  writes no table: the command exits 1, and run-all records `uxm_status=failed`. The table gains
  a `total` column, the reads classified; a marker with none has `U`, `X` and `M` empty (`NaN`)
  rather than 0. The unused `pe_type` argument, and the documented `--type` option that did not
  exist, are gone.
- **The UXM docs say what it counts: reads, not fragments.** They said each fragment is
  classified by its CpG methylation within the marker, as in Loyfer et al. UXM classifies each
  read on its own by every CpG call in its `XM` string: both mates of a pair count, calls outside
  the marker count, one call is enough, and QC-fail reads and improper pairs are kept. Its shares
  are therefore not yet comparable with the atlas the bundled markers come from, nor usable for
  the cell-type deconvolution the docs offered them for. `uxm.md` now says so and how they
  differ, and #119 holds the design for counting fragments as `wgbstools` does. The HTML
  report's UXM caption and explanation, `output-files.md` (which also called M "fully
  methylated": it is at least 75% of a read's calls), the features overview, the Nextflow
  module and the data README say the same; the data README now names the marker file UXM reads.
  None of run-all's read filters (`--mapq`, `--minlen`, `--maxlen`, `--skip-duplicates`,
  `--require-proper-pair`, `--exclude-regions`) reaches UXM; their help texts, the Nextflow
  parameter page and the pipeline's `--help` now say so. UXM's own mapping-quality floor, 20, is
  now the named constant `MAP_QUALITY`, pinned in `claims.py` as `MIN_CPG` is. The overview's
  `run-all` and `uxm` examples gain the `-i` they need. No output changes.
  `test_uxm_counts_what_its_page_says` pins which reads the page says count and how they are
  classified, and `test_run_all_read_filters_do_not_reach_uxm` that run-all's `--mapq` and
  `--require-proper-pair` do not reach UXM; each fails until the page and the code agree again.
- **`validate-output` checks UXM's values, not only that the file exists.** Only the tables kreview
  reads had column rules, so the all-zero UXM tables passed. A wrong value is no less wrong for
  kreview not reading it, and UXM ships in Parquet and `features.json`: it now has column rules,
  checked at ERROR like any table's: `total`, `U`, `X` and `M` must differ between samples, and each
  table must keep what UXM promises (`UXM.UXM_SHARES_FOLLOW_TOTAL`): some marker has a classified
  read, and `U`, `X` and `M` are `NaN` where `total` is 0 and sum to 1 elsewhere. They need not
  differ between markers: on a few custom markers, every one covered, markers share a count or a
  share by biology. Whether kreview reads a table sets only the severity of its absence and of the
  stage findings about it (WARN for UXM), and each table declares it once, on its rule
  (`TableRule.consumed`). The genome-wide `.OCF.parquet` was declared both ways, so an absent one
  was an ERROR and a WARN; it is now one ERROR: kreview does not read it, but every run with OCF
  writes it and its `.sync`, so an absent one is a table the run dropped. The on- and off-target
  `.sync` tables are graded as the on- and off-target summaries they are written with. Under
  `--strict-validation`, run-all now fails on a malformed UXM table (a table from before `total`
  existed is `UXM.MISSING_COLUMN.total`) and on one that breaks that promise, such as a table that
  counted nothing. `describe-output` and `report` label a table like UXM *checked*: checked when
  present, and not a fault when absent.
- **The degeneracy check fingerprints every row it reads, not the first 2000.** Two tables equal
  over their first 2000 rows had one signature, so the UXM tables of a capture panel, whose first
  2000 markers can be uncovered in every sample, would have been reported as one degenerate
  table. The cap's reason, WPS's 200-float vectors, is already bounded where the table is read
  (256 rows); every other table is read whole. Fingerprints are now version 2, and
  `validate-cohort` refuses the version-1 fingerprints earlier runs wrote, run-all's
  `{sample}.fingerprint.json` included (`FINGERPRINT.UNREADABLE`): regenerate them with
  `krewlyzer validate-output --fingerprint-out`.
- **A table read back after a write refuses a row wider than its header.** pandas takes such a
  row's first field as the index and shifts the rest left, every column keeping its name: UXM's
  error rows came back with `region` as the index and `M` empty, and were written to Parquet that
  way. `read_exact_table`, which reads back the TSV a Rust step wrote, now raises `ValueError`
  naming the file.
- **`region-entropy` finds, checks and reports its GC factor tables as run-all does.** It
  looked the tables up itself and missed part of what run-all's feature pass does with them. It
  warned of a missing off-target table without saying whether re-extracting helps (for a panel
  whose targets hold almost every fragment it does not), and a panel with no on-target table
  corrected its on-target fragments with the off-target one without a word. A table it could not
  read ended in a traceback from Rust's loader. region-entropy and run-all's feature pass now find
  and check their tables with `resolve_feature_gc_tables` and report them with
  `report_gc_tables`, one warning text. region-entropy refuses an unreadable table before writing
  anything. run-all's mFSD takes the tables the feature pass chose instead of looking them up again,
  unchecked, and repeating its warnings without the remedy
  (`tests/invariants/test_gc_table_consumers.py`).
- **A sample's GC record is extraction's, and no later tool changes it.** The record's
  `gc_factors_*` and `gc_correction_applied_*` were written by the first GC-correcting tool to reach
  it, and every later single tool kept them, whatever it did itself. `fsd` then `wps
  --no-gc-correct` left an uncorrected WPS recorded as corrected, and `build-pon --from-outputs`
  accepted the donor; so did `fsd`, then `wps` once the off-target table was gone. `fsd
  --no-gc-correct` then `fsc` left a corrected FSC recorded as uncorrected. A folder whose first
  tool corrects nothing (`motif`) or records nothing (`region-entropy`) never got the columns, and
  `--from-outputs` refused it as written before the GC-lookup fix. Extraction (`extract`, run-all,
  `build-pon` from a BAM) now records the choice before any feature is computed, through the
  resolver every tool uses, and a single tool never writes it: a record without the columns, as
  0.9.x wrote, stays without them and is still refused. The validate report's GC chart says when the
  record shows a table fitted but not applied (`tests/invariants/test_gc_choice_record.py`).
- **A `build-pon --keep-sample-outputs` cache carries each donor's record, and only this build's
  files.** A successful build ends by printing the `--from-outputs` command that rebuilds the PON
  from the cache without re-reading a BAM, and that rebuild refused every donor as written before
  the GC-lookup fix: it reads each donor's GC provenance from its record (`{sample}.metadata`), and
  the PON build wrote none. run-all and `extract` write the record through
  `write_extraction_outputs`; the build's per-donor path wrote the two factor tables itself and
  skipped it. `write_extraction_outputs` now writes the on-target table too, under one rule (GC
  correction on, and target regions given), and run-all, `extract` and the build all call it
  (`tests/invariants/test_pon_cache_record.py` compares the build's record with `extract`'s for
  the same settings). A record makes an earlier build's folders readable too, so the cache must
  now hold this build's files only: `--keep-sample-outputs` must be a new or empty directory, and
  one an earlier run used is refused before any work, naming `--from-outputs` to rebuild from it.
  Reused, the printed rebuild would have built from an earlier build's donors as well, read an
  earlier record for a donor this build failed or read from a BED, or judged a donor by an earlier
  run's `.metadata.parquet` where the build judged it by its own TSV record; the in-process build
  would have collected an earlier build's region-MDS tables for a donor whose own were not
  written. The printed command now comes with what `--from-outputs` would make of each folder
  (`incomplete_reason`): how many donors it can rebuild from, and each one it refuses with the
  reason, such as a donor given as a BED, which the build does not extract, so its folder holds no
  record and no motif tables. With none to rebuild from, no command is printed.

  > **Output change:** each donor's folder in a kept cache gains `{sample}.metadata.tsv` and the
  > BED's tabix index. `build-pon` refuses a `--keep-sample-outputs` directory that holds
  > anything, so a rerun of `scripts/build_pon.sh` needs a new `KEEP_DIR`.
- **`krewlyzer extract --no-gc-correct` applies the assay's targets and the bundled blacklist.**
  `extract` built its AssetManager only under `--gc-correct`, and both the assay's bundled
  targets and the genome's blacklist are resolved through it. So `extract --no-gc-correct -A xs1`
  ran in WGS mode with no blacklist and exited 0, while run-all, which always builds the
  AssetManager, ran the same sample in panel mode with the blacklist applied. `extract` now
  builds it whatever the flag says; `--no-gc-correct` turns off the factor tables and nothing
  else. So `--no-gc-correct` now applies the genome's bundled blacklist by default; an empty `-x`
  file excludes nothing. An unknown genome (`-G hg99`) or a `KREWLYZER_DATA_DIR` that does not
  exist is an error, as in run-all: with `--gc-correct`, `extract` used to warn, disable GC
  correction and carry on without the targets and the blacklist, and with `--no-gc-correct` it
  ran without them. Held by
  `tests/invariants/test_extract_assets_without_gc.py`, which also runs run-all on the same
  sample and compares the regions each hands to extraction.
- **A named assay or the default blacklist whose bundled file is missing is an error, not WGS.**
  For a genome krewlyzer knows whose data folder lacks the files, `resolve_target_regions` took a
  named panel assay's missing targets for WGS, at debug level, and `resolve_exclude_regions` only
  warned that the blacklist was missing. So `extract -A xs1` and `run-all -A xs1` exited 0 with
  `assay=xs1` and `panel_mode=False` in the record and the blacklisted fragments kept: a panel
  sample measured as WGS. Every tool that takes `--assay` (`extract`, `run-all`, `fsc`, `fsd`,
  `fsr`, `wps`, `ocf`, `region-entropy`, `motif`, `build-pon`) now stops with an error naming
  where it looked: pass `--target-regions`, or `--skip-target-regions` or `--assay wgs` if WGS is
  meant. `wgs` has no bundled targets by design and is unchanged. `build-pon` with a custom assay
  name and no `-T` built a WGS-mode PON under that name; it now needs `-T` or
  `--skip-target-regions`, and its "rebuild from the kept outputs" hint carries `-T` or
  `--skip-target-regions` and `-G`. A missing bundled blacklist is an error in `extract`,
  `run-all` and `motif` unless `-x/--exclude-regions` is given (an empty file excludes nothing).
  A bundled targets file or blacklist that is a Git LFS pointer (a clone that skipped
  `git lfs pull`) counts as missing: it passed the existence check, so the targets were read as
  a panel of nothing and the blacklist excluded nothing. An explicit `-T/--target-regions` that
  does not exist is an error too: it was warned about and the sample then ran as WGS. When the
  data folder itself is absent (a pip install without the data clone: the wheel has no `data/`),
  these errors say so and name `KREWLYZER_DATA_DIR`; a command that needs nothing bundled still
  runs. A `KREWLYZER_DATA_DIR` that names a file rather than a directory is an error. Held by
  `tests/invariants/test_missing_bundled_assets.py`, which points `KREWLYZER_DATA_DIR` at a folder
  with every genome directory and none of the files, then at one holding LFS pointers, and runs
  extract (with and without `--gc-correct`) and run-all. An explicit `-T` or `-x` that is an LFS
  pointer is refused the same way. Five tests that take the bundled blacklist by default are now
  marked `requires_data` (without the data, or with only its LFS pointers, they had run without
  one), and the synthetic motif test passes the harness's own blacklist.
- **Nextflow: an unknown `--genome` stops the run at launch.** It failed every extract task
  instead, which the institutional retry-then-ignore error strategy turned into a run that
  finished with no samples. `nextflow_schema.json` now lists the builds as an enum, and `main.nf`
  checks `params.genome` against that list before any task is submitted (nothing validated
  params against the schema). Held by `tests/unit/test_nextflow_genome.py`, which also checks
  the enum against the builds the CLI accepts.
- **Nextflow: every samplesheet row reaches the tools it names, or stops the run at launch.** A
  row with only a `bed` ran nothing and exited 0: the parse routed rows to the BED tools by the
  slot holding `meth_bam`, so a BED was read only when a `meth_bam` was also set. Run-all mode
  dropped every row without a `bam`, and a row with both a `bam` and a `bed` ignored the BED
  without a word. In tool-level mode a row with a `meth_bam`, or a `maf` or `vcf`, and no BAM
  crashed a task on a null path. A row wider or narrower than the header was misread, since
  `splitCsv` drops extra fields and fills missing ones (a MAF landed in `single_sample_maf`, so
  mFSD was skipped); two rows of one sample wrote into one folder; a `#` line holding a comma
  crashed the parse. A misspelled column (`methbam`) was read as absent, so its tool never ran; a
  column named twice kept only its last value; a `#` line before the header was taken as the
  header; a second header line ran as a sample named `sample`. `samplesheetRows` now reads the
  samplesheet while the workflow is built and refuses, in one error naming each line, what the
  pipeline cannot run: a column it does not read, a column named twice, a repeated header, the
  wrong number of fields, no sample name, a sample on a second row, no `bam` in run-all mode,
  nothing to run, or a `maf` or `vcf` with no BAM for mFSD to read. `#` lines and lines of empty
  fields are skipped, before the header too, and every value is trimmed once, so `XS1 ` resolves
  its assay's PON. Every closure over the parsed rows names its slots instead of indexing them,
  and a row with both `bam` and `bed` warns that the BED is ignored. Six example rows in `docs/`
  and `nextflow/samplesheet.csv` were misaligned the same way and are fixed, and
  `docs/nextflow/samplesheet.md` says which mode runs each kind of row. `validate-output --expect`
  reads a samplesheet as the pipeline does, comments and lines of empty fields skipped before the
  header too, a byte-order mark and spaces around column names dropped: the shipped example's five
  comments are no longer five samples reported missing, and a sheet saved as Excel's "CSV UTF-8"
  is no longer refused. Held by `tests/unit/test_nextflow_samplesheet.py` (renamed from
  `test_nextflow_samplesheet_vcf.py`), which also checks every example samplesheet against its
  header, and by `tests/nextflow_stub/`, which runs the pipeline with `-stub` on samplesheets of
  each kind of row when `KREWLYZER_NEXTFLOW` names a Nextflow (local only).
- **Nextflow: what a samplesheet row reads must exist, and its assay be one the pipeline knows.**
  A missing BAM, MAF, VCF, BED, PON or targets file, or a BAM with no index, passed the launch and
  failed the task that read it; under a retry-then-ignore profile the sample was dropped and the
  run reported complete. A `meth_bam` with no index made UXM count nothing and exit 0, and in
  run-all mode, the default, no `meth_bam` index was staged at all, so it did that for every
  sample with a `meth_bam`: RUNALL now stages it. An unknown assay (`xs3`) failed every task, or,
  given targets, ran with no PON, genome-wide WPS anchors and no gene tables. Assay codes were
  case-sensitive: a `wgs` row ran region-MDS and recorded `assay=wgs`, which a `WGS` row does
  not. The launch check
  now refuses, in its one error, an assay other than `XS1`, `XS2` or `WGS` (in any case; a row for
  another panel leaves it empty and gives `pon` and `targets`), a path the row's route reads that
  does not exist, a BAM it reads with no `.bai`, and a `--targets`, `--wps_anchors` or
  `--wps_background` that does not exist. A path the route does not read may be
  missing: a `vcf` beside a `maf`, a `bed` beside a `bam`, an `mfsd_bam` with no variants (now not
  staged either, with a warning, so a run that copies its inputs does not fail on it), a `pon` or
  `targets` on a row no BAM or BED tool reads or under its skip flag. The assay is handed on in
  upper case, and each BAM is staged with the index the check found; an index named `k.bai` beside
  `x.bam/k.bam` is now found (the old lookup tried `x.bai/k.bai`). A path holding `[`, `*`, `?` or
  `{`, in the samplesheet or given as `--samplesheet`, `--ref`, `--wps_background` or
  `--pon_model`, is read as a name, not a glob. The error now opens "The pipeline cannot run the
  samplesheet". On `-resume`, every run-all task runs again (RUNALL takes the `meth_bam` index as
  a new input), and SPLIT_MAF for a MAF shared with a row whose assay was written in lower case;
  in tool-level mode only such a row's tasks run again. A `wgs` row no longer writes region-MDS
  tables. `--help` lists `mfsd_bam` among the columns. Held by
  `tests/unit/test_nextflow_samplesheet.py` and `tests/nextflow_stub/`.
- **`extract` no longer replaces a record run-all or a single tool wrote into.** Run into a folder
  `run-all` had finished (`run-all -A xs1`, then `extract -A xs1`), it rewrote
  `{sample}.metadata.parquet`, downstream's completion marker, with extraction's fields alone:
  about thirty columns dropped, `krewlyzer_version`, `pon_applied` and every `{stage}_status` among
  them. `validate-output` errors rose, but a reader of the marker alone still saw a complete
  sample. It now stops before writing anything when any copy of the record (`.tsv`, `.tsv.gz`,
  `.parquet`) holds a provenance column or a stage status, which only run-all and the single tools
  write, or when any table the output contract declares beside its own exists for the sample, in
  any format, but UXM's, which reads the BAM at a fixed mapq and never the BED
  (`output_provenance.refuse_to_replace_a_later_record`, `contract.feature_table_suffixes`). The
  record alone was not enough: a run-all killed between writing the record and stamping it, or a
  folder from before provenance, has feature tables beside a record that looks like extraction's,
  and `extract` with new filters replaced the BED and the marker under them. Updating only its own
  fields was not enough either: a new BED from other filters would leave every table made from the
  old one under its recorded `ran`. A rerun of `extract` into a folder it wrote alone is still
  allowed.
- **The record's filters and GC flag say what the run did.** `write_extraction_outputs` wrote
  `filters_mapq` 20, `filters_min_length` 65 and `filters_max_length` 1000 whatever the run used;
  they now come from the `ExtractionResult`, which carries the filters `extract_sample` applied,
  and a result without them is refused rather than recorded with a default.
  `gc_correction_computed` was `True` whenever the factor computation returned, including when
  Rust fitted no length bin, returned 0 and wrote no table; it is now `True` only when a table was
  written, and `extract` logs a factor table (and the metadata file, which it named
  `.metadata.json`) only when it exists. A factor computation that raised (an unreadable GC reference,
  for one) is now warned about rather than logged at debug. Each
  record value is pinned by two runs that must record two different values
  (`tests/invariants/test_extract_record.py`).
- **A GC factor table is written in every format or none, and named only when written.** With
  `-F both`, Rust wrote the TSV factor table and then failed on the Parquet one: the record said
  `gc_correction_computed=False` while a `.tsv` table sat in the folder, and every tool reading it
  found and used that table. Extraction's Rust writer (`compute_and_write_gc_factors`), now the
  only one (see Changed), writes every format or none, removing what it wrote before raising
  (`gc_correction::write_factor_tables`). run-all's on-target write logged "Wrote 0 ... GC
  factors", and `process_sample`'s (`build-pon`) two writes "Computed 0", when nothing was fitted
  or written, and a population with no observations at all (a panel
  whose targets no fragment reaches) was skipped without a word. Every write from extraction's
  observations now goes through one helper, `sample_processor.write_gc_factor_table`, which names
  a table only when it wrote one and warns, per population, when there was nothing to fit, none
  could be fitted, or the computation failed (`tests/invariants/test_factor_table_writes.py`, which
  pins each write site).
- **run-all no longer scores a BED extracted with other filters.** `extract --mapq 30 -F parquet`
  then `run-all` (mapq 20) into the same folder exited 0: the BED existed, so run-all kept it and
  extract's record, and read the BAM again at mapq 20 for the motif tables. Two filter sets under
  one record. `extract -x` with another blacklist was the same case. The five read filters and the
  blacklist are now settings a rerun is checked against (`output_provenance.FILTER_FIELDS`):
  run-all, `extract`, `motif`, `region-mds` (the three filters it takes; it applies no blacklist)
  and `mfsd` (the five read filters, which run-all gives it) refuse a run whose filters differ
  from the record's, before writing anything. The record gains `filters_skip_duplicates` and
  `filters_require_proper_pair`, which it did not hold, and `filters_blacklist_sha256`: the SHA-256
  of the blacklist file's bytes, so the same file at another path (the bundled one sits at another
  path in every install) is the same blacklist, and an edited one under the same name is not. A
  record without them was written before the filters were recorded truthfully (every record a
  release wrote said 20/65/1000), so its values are not compared. `-x` given a directory is
  refused, as a missing file is, and so is anything else not a regular file (a pipe, as process
  substitution gives, or a device): the digest reads it before the filter does, so a pipe would
  leave the filter nothing and `/dev/zero` would never end. `-x /dev/null` excludes nothing.
  run-all extracts that folder's BED again rather than reuse it, as it now does a BED with no
  record beside it, unless feature tables were made from it, whether or not it is still there: then
  it refuses, like `extract`, so a run-all folder whose record lacks these columns, from any
  earlier build, is rerun into a fresh output folder. `motif`, `region-mds` and `mfsd`, which
  cannot extract again, refuse such a folder when it holds the BED or tables another step made
  (their own they replace), and otherwise warn that the filters could not be compared: one check
  for all four (`output_provenance.refuse_tables_of_unrecorded_filters`). The BED counts, so the
  order the tools run in no longer decides: `motif --minlen 150` over an old `extract` folder
  warned and ran, and `fsd` then read the BED unchecked. run-all also refuses a folder of tables
  with no record beside it, since its record would vouch for them; a single tool writes no record
  there, and runs. The tools reading the BED compare a BED from another folder with the output
  folder's record: `fsd -i a/S.bed.gz -o b` rewrote b's FSD from a's minlen-150 fragments under b's
  record, which says 65. Another genome, assay, targets (the GC factor table beside the BED comes
  with it), other filters or another blacklist are refused, and so is a BED or a folder whose
  record cannot name the filters, or a BED whose record beside it cannot be read; so is a BED not
  named for the sample (`fsd -i b/T.bed.gz -s S` in a folder two samples share), whatever made it.
  A link to a BED is followed to its end, as the reader follows it, and judged, with the GC factor
  table beside it, at the last file along it that an extraction claims
  (`output_provenance.bed_as_extracted`, `gc_assets.resolve_gc_factors`): `fsd -i c/S.bed.gz -o b`
  over `c/S.bed.gz -> b/S.bed.gz` reads b's own BED, and was refused; `fsd -i b/S.bed.gz -o b` over
  `b/S.bed.gz -> a/S.bed.gz`, or through a renamed link
  (`b/S.bed.gz -> b/S.v1.bed.gz -> a/S.bed.gz`), read a's minlen-150 fragments under b's record,
  and is refused. A file of another name no extraction claims (a versioned `S.v1.bed.gz` beside the
  link with no record of that name, or a git-annex, DataLad or DVC object in a store holding no
  file named `*.metadata.*`) holds the BED of the link's own folder, read with the table beside the
  link: judged by it, the folder's own BED was refused as another sample's, and the tools refitted
  GC factors and removed extract's table. A renamed file in another folder holding any record is
  that folder's, and is refused as not named for the sample. `extract` and run-all refuse a folder
  where a file extraction writes (the BED, its index, the record, a GC factor table) is a link:
  written through, `b/S.bed.gz -> a/S.bed.gz` rewrote a's BED under a's record, and nothing in b
  could see it (`output_provenance.refuse_links_where_extraction_writes`). A link to a feature
  table is not refused: a tool that writes the table writes through it. From the sample's own BED
  in the folder, or into a folder without a record (Nextflow's tasks), they run as before
  (`output_provenance.refuse_a_bed_the_record_does_not_describe`,
  `tests/invariants/test_rerun_bed.py`); a samplesheet BED that Nextflow stages as a link, a route
  the pipeline cannot reach today, is read with the GC factor table beside its source, where there
  is one.
- **Tool-level Nextflow mode refuses a sample run-all published.** Every tool-level module
  publishes into `{outdir}/{sample}/`, holding back only extract's record. A `--use_runall false`
  run into an `--outdir` where run-all had published the sample therefore replaced its BED, GC
  factor tables and feature tables while run-all's `{sample}.metadata.*` -- downstream's
  completion marker -- still said `ran`, and a factor table the new extraction did not fit was
  left in place. The CLI refuses such a rerun, but each task starts in an empty work folder and
  never sees the published one. The `TOOL_LEVEL` subworkflow now lists each sample's published
  folder for a record (`*.metadata.parquet`, `.tsv`, `.tsv.gz`, whatever its prefix) before any of
  that sample's tool-level tasks runs, and stops with an error naming the sample and the file;
  samples are checked as they arrive, so others may already have published. A tool-level run
  publishes no record, so its own `-resume` is not refused. run-all over a tool-level folder is
  still not checked (`tests/unit/test_tool_level_modules.py`).
- **Tool-level Nextflow mode (`--use_runall false`) runs, and publishes run-all's tables.**
  Measured on the synthetic sample, it could not produce a sample. Eight outputs in six modules
  required a `*.X.tsv` under the Parquet default (`fsc`, `fsr`, `fsd`, `ocf`, `motif` twice,
  `region_mds` twice). `motif` was handed the BED, in a tuple one item short, where it reads the
  BAM. And no module had a `publishDir`, so even a green run would have left `--outdir` empty.
  Had any table been written, a panel sample's would not have been run-all's:
  - `fsr`, `fsd`, `wps`, `ocf`, `motif` and `region-entropy` were given no assay, and `extract`
    the pipeline-wide `params.assay` rather than the sample's;
  - `fsd`, `wps` and `ocf` were given the pipeline-wide targets, five tools the pipeline-wide PON
    and `motif` none, and `wps` the pipeline-wide anchors, instead of the ones `INPUT_CHECK`
    resolves per sample for run-all;
  - none of the scorers was given `--skip-pon` or `--pon-variant`;
  - `extract` and `motif` ignored run-all's read filters, and `motif` the blacklist (see
    Changed);
  - panel FSC/FSR were written at 5 Mb windows, where run-all writes 100 kb bins (see Changed);
  - `mfsd` read the main BAM where run-all reads the samplesheet's duplex `mfsd_bam` with duplex
    weighting on, and wrote a `mFSD.distributions` table run-all does not.

  Every module now takes the sample's assay (run-all's rule), PON, targets and WPS anchors, and
  each option run-all passes that its tool takes. Each declares the tables run-all's module
  declares for its stage, as `*.X.{parquet,tsv,tsv.gz}`: required where every run writes it,
  optional for the panel, on-target and data-dependent tables (`OCF.ontarget` was written and
  dropped). Each publishes into `{outdir}/{sample}/` as run-all does. `fsc_counts` is published
  by `fsc` only, and `region-entropy`'s Rust intermediates (`*.raw.tsv`) by none. The unused
  `params.assay` is removed. Region-MDS now runs only for a sample with an assay, as under
  run-all: without one it fell back to the WGS gene BED and wrote `MDS.exon/gene` tables run-all
  never writes.
  - **Still different from run-all:** no `TFBS/ATAC.sync` tables (#100); mFSD is not
    GC-corrected (run-all passes extract's factors; the GC redesign decides how a BAM-only tool
    chooses its table); `--region_mds_e1_only` is not applied, as `region-mds` has no such
    option; a sample with no variants gets a 0-row mFSD table, where run-all records
    `no_variants` and writes none; and on a genome with no bundled OCF regions (hg38) the `ocf`
    task fails for want of its tables, where run-all skips OCF.
  - **No completion marker yet.** Extraction's record is deliberately not published: it has no
    `krewlyzer_version` or `pon_applied` and would appear before any feature table. So a
    tool-level sample is not yet read downstream, and `validate-output` reports
    `COMPLETION.MARKER_ABSENT`; run-all remains the mode for cohorts. A record an earlier run-all
    left in the same `--outdir` is not removed, and would mark the sample complete.
  - Held by `tests/invariants/test_tool_level_matches_runall.py` (run-all and each tool on the
    synthetic sample, panel and WGS: the same files, with the same contents; the tables with
    no data on that sample, so equal by being empty, are named with the reason, and any other
    that comes out empty fails),
    `tests/invariants/test_tool_level_outputs.py` (every file each tool writes, in three formats
    and both modes, is declared, and every required pattern is written) and
    `tests/unit/test_tool_level_modules.py` (option parity with run-all's module, per-sample
    settings, each process given a tuple of its input's size, every table run-all's module
    declares declared by a tool module, emits, publishing, stubs).

- **mFSD and UXM leave only the run's formats.** Rust writes each as `.tsv`; both stages converted
  it and never removed it, so every Parquet run left a `.mFSD.tsv` / `.UXM.tsv` beside the
  `.parquet` (and `both --compress` a plain `.tsv` beside the `.tsv.gz`), and `--output-format tsv
  --compress` never gzipped `mFSD.distributions`. A stray format is what `resolve_table_path`
  readers pick first and what `validate-output` now reports (`FORMAT.MIXED`). One helper,
  `output_utils.convert_rust_tsv`, converts and removes the raw TSV unless it is an output, and
  raises when Rust wrote nothing: the stage used to log a warning and be recorded as `ran` with no
  table. The tool-level Nextflow `mfsd` and `uxm` modules declared a required `.tsv` output, met
  only by that leftover under Parquet; they now take the run's format (uxm's emit is renamed
  `table`). The other tool-level modules are fixed in the entry above.

- **The Nextflow samplesheet's `vcf` column reaches mFSD.** It was parsed and documented, and
  ignored in both modes. The only code that routed it, `INPUT_CHECK`'s `runall` emit, was never
  read by the workflow. Run-all mode built its tuple from the MAF alone, so a VCF-only sample got
  FILTER_MAF's header-only placeholder and `mfsd_status=no_variants`. Tool-level mode selected
  mFSD samples by their MAF and dropped VCF-only samples entirely. A VCF now goes straight to
  run-all's `--variants` and to tool-level `krewlyzer mfsd -V`, skipping SPLIT_MAF and FILTER_MAF,
  which read only MAF. When a row sets both `maf` and `vcf`, the MAF is used and a warning names
  the sample. The `runall` emit is gone. A new test fails for any `INPUT_CHECK` emit the workflow
  does not read, and requires the VCF channel to choose its BAM as the MAF channels do. Samples
  without a VCF hash as before, so `-resume` still hits for them. The VCF example rows in
  `docs/nextflow/samplesheet.md` and `nextflow/samplesheet.csv` had one field too many and one too
  few, which put the assay in the wrong column. Both are corrected.
- **mFSD reads gzipped variant files.** A `.vcf.gz` (or a gzipped MAF) failed in two places. The
  Rust reader read the file as plain text, so mFSD failed. Before that, run-all's variant-line
  count raised `UnicodeDecodeError` and stopped the whole run, with no stage recorded. Both now
  recognise gzip from the file's first two bytes, not its name, and read every bgzip block. A
  single-member decoder would stop after the first block and drop the remaining variants without
  an error. The pipeline's SPLIT_MAF (run-all) and FILTER_MAF (tool-level) steps read the MAF
  before mFSD does, also as plain text, so a `.maf.gz` in the samplesheet failed there; they now
  recognise gzip the same way. `tests/unit/test_split_maf_logic.py` and
  `tests/unit/test_filter_maf_logic.py` run each script on a plain and a gzipped copy.
- **`--skip_pon` and `--skip_target_regions` no longer fail the task in the Nextflow pipeline.**
  The input_check resolvers (`resolvePon`, `resolveTargets`) still returned the samplesheet's
  file, the assay's bundled file or `--pon_model` / `--targets` when the matching skip flag was
  set, so a module was handed `--pon-model X` and `--skip-pon` together (or `--target-regions X`
  and `--skip-target-regions`), a pair `asset_resolution` rejects with `ValueError`. Under a
  retry-then-ignore error strategy the run reported complete with those tables missing. Each
  resolver now returns nothing when its skip flag is set, ahead of every other source, the
  samplesheet included, and the once-per-run PON validation no longer runs under `--skip_pon`, so
  a missing or invalid `--pon_model` cannot stop a run that will not use it. This covers run-all
  and every tool-level module, which take their PON and targets from the resolvers and pass
  `--skip-pon` (see the tool-level entry above). `tests/unit/test_nextflow_skip_flags.py` pins
  both guards and the resolvers' order.
- **Optional stages that were asked for and produced nothing now say so.** A `--variants` file
  that does not exist was skipped with no log line at all; a `--bisulfite-bam` that does not
  exist, a gene BED missing for the assay, and missing TFBS or ATAC regions were skipped quietly
  too. Each is now warned about and recorded as `unavailable`. A `--mfsd-bam` that does not exist
  fails mFSD (`FileNotFoundError`) instead of silently running on the main BAM with duplex
  weighting off. A panel WPS failure is logged at warning, not debug. Region-MDS's PON z-scoring
  could fail inside a `try` that logged a warning; an unreadable gene table there is now a failure
  rather than a skip, and both are recorded.
- **run-all re-runs the motif step when its cached tables were made under another PON.** The
  cache reused the motif tables whatever PON was in use, so a run without a PON followed by one
  with a PON shipped `pon_applied=True` beside an MDS with no z-score. It now reuses them only
  when the sample's record names the PON now in use (or none, for none) and, for a PON with an
  MDS baseline, records the MDS z-score as `ran`: a single tool can name the PON in the record
  having scored only its own tables.
- **The run-all motif cache looks for this run's format.** It checked hard-coded `.tsv` names, so a
  Parquet run-all into a folder a TSV run had used found them, skipped the motif step, and wrote
  **no Parquet motif tables** -- the only kind downstream reads; and under Parquet or `--compress`
  alone it never reused anything. It now requires every motif table the run writes (`EndMotif`,
  `EndMotif1mer`, `BreakPointMotif`, `MDS`, and their on-target tables in panel mode) in every
  format it writes. `output_utils.table_paths` states those file names once, for the cache, the
  record readers, the stage-outcome writer and the motif writer, which each spelled them out.
- **A PON is identified by its baselines, not its name.** The record named a PON by basename and
  `pon_cohort_digest`, a hash of the donors' names, so a PON rebuilt in place from the same donors
  passed as the same PON: run-all reused motif tables z-scored under the old baselines beside
  features scored under the new, and the one-PON-per-sample check let a single tool through. The
  record now carries `pon_digest`, a sha256 of the PON's baseline rows computed on load (about 1.5 s
  for the largest bundled model), which `stamp-pon` does not change. The motif cache requires it;
  the one-PON check compares it, falling back to name and cohort digest for a record written before
  it existed. Array and dict cells (WPS profiles, k-mer baselines) are hashed as exact float64 and
  sorted JSON: a string form rounds to eight digits and would miss a change in the ninth.
  A copy of the same PON under another file name is now the same PON, as its baselines are.
- **`motif` records the PON only if the MDS z-score was written.** It recorded `pon_applied` from
  the PON having an MDS baseline, which held even when the z-score then failed.
- **The whole-sample MDS z-score reads the table this run wrote.** The append read Parquet-first,
  so a TSV run beside an earlier run's `.MDS.parquet` read that file, found its `mds_z`, and
  skipped the append: the fresh `.MDS.tsv` shipped with no z-score. It now reads the exact file,
  as the on-target append already did.
- **UXM runs under run-all.** run-all called the `uxm` typer command as a plain function and
  passed no `threads`, so a typer `OptionInfo` reached `threads > 0` and raised `TypeError` on
  every run-all given `--bisulfite-bam`. The catch-all logged "UXM failed" and carried on, so no
  run-all since 0.5.0 (when `genome` was inserted before `threads`) has written a UXM table. Region-MDS was called the same way without `pon_variant`, so an
  `OptionInfo` reached the PON lookup in place of `--pon-variant`. `uxm`, `mfsd` and `region-mds`
  now each have a stage function (`uxm_stage`, `mfsd_stage`, `region_mds_stage`) that takes plain
  arguments and raises the real exception; the commands wrap it and exit as before, and run-all
  calls the stage.
- **A PON you asked for that cannot be used stops the run.** An unreadable PON, one the version
  guard refused, and a `--pon-model` path that does not exist all used to end in a warning and an
  **unscored** run, recorded as `pon_applied=False` -- the same as a deliberate `--skip-pon` -- so
  `validate-output` stopped requiring every z-score column. `load_pon_model` now raises
  `UnusablePonError` and `resolve_pon_model` raises on a missing explicit path, in run-all and
  every single tool alike, and **before any work**, so a refused PON no longer leaves unscored
  tables behind. `region-entropy` never ran the version guard at all (Rust read the PON path
  directly), and `region-mds` loaded its PON inside a `try` that would have swallowed the error.
  A bundled PON that is not available for an assay is still a normal unscored run; one that is
  present but unreadable (for example an un-pulled git-LFS pointer) now stops the run. In
  Nextflow tool-level mode, a `--pon_model` path the task cannot see now fails the task instead
  of giving an unscored result.
- **A single tool keeps the sample's record.** `fsc`, `fsd`, `fsr`, `ocf` and `wps` rewrote
  `pon_applied` and `gc_factors_*` for the whole sample, so `krewlyzer fsc --skip-pon` into a
  run-all directory told `validate-output` to stop requiring every other table's z columns. Only
  run-all and the PON build now rewrite the record. A single tool fills it in where none exists
  (after `extract`) and otherwise may only raise `pon_applied`, so that flag does not depend on the
  order single tools ran in, and a table one of them left unscored is flagged rather than hidden.
  A single tool also refuses, before any work, to score a sample against a PON other than the one
  its record names: tables from two PONs under one record would otherwise go unnoticed. The
  standalone scorers (`motif`, `region-entropy`, `region-mds`), which do not go through
  `run_features`, now write their PON into the record once they have scored, so the next tool is
  checked against it.
- **The metadata stamp reads the file this run wrote.** It found `.tsv` first and then read
  Parquet first, so a TSV run beside an earlier run's `.parquet` wrote the earlier run's row back.
- **A rerun into a used folder ships this run's tables.** The Rust pass writes FSC counts, OCF and
  the TFBS/ATAC sync tables as plain TSV, and Python read each back Parquet-first to normalise it
  and write the run's formats. A rerun in the same format found the earlier run's `.parquet` beside
  the fresh TSV and used it: FSC and FSR, on-target included, were computed from the first run's
  counts, and OCF and the sync tables were the first run's, copied. The format guard refuses only
  a change of format, and the stale table carries this run's name and format, so neither it nor
  `validate-output` could tell. Each of these reads now names the file this run wrote
  (`read_exact_table`), as do the FSC gene, region and E1 steps (a TSV run beside an earlier
  Parquet run scored that run's tables), the region-entropy loader, and the PON build's `MDS.exon`
  baseline, which was fitted from a `.parquet` an earlier run had left in a kept cache rather than
  the TSV each donor wrote. Region entropy also removes its output before Rust writes it: whether
  Rust wrote is asked by looking for that file, so an earlier run's was taken for this run's. No
  `core` processor module imports the resolving readers now, and a test fails if one does.
- **FSD reads the table this run's format wrote.** It resolved `.tsv` first, so under `--compress`
  it took the uncompressed log-ratios an earlier run with a PON had left and normalised them a
  second time. `output_utils.written_table` names the file a run of a format wrote -- the Parquet
  where there is one, so under `both` the log-ratios now come from the full-precision table rather
  than the TSV rounded to four decimals. Without a PON, or with one that has no rows for the
  baseline asked for (a custom PON without `fsd_baseline_ontarget`, where the normaliser writes
  nothing), FSD is no longer rewritten: Rust has written exactly the run's formats, and its tables
  ship as written, the second case with a warning that they are raw counts. The rewrite warned
  "FSD output not found for format conversion" on every Parquet or compressed run, and under
  `--compress` could ship an earlier run's log-ratios as this run's counts. The normaliser now
  writes to a name of its own, removed before and after, so what is read back is what it wrote. A run with a PON no longer leaves an
  uncompressed `FSD.tsv` beside its `FSD.tsv.gz` for the next run to read.

- **MDS is the same in two runs of the same input.** `compute_mds` summed the entropy over a
  Python `set` of k-mers, which iterates in the per-process string-hash order, so the sum ran in
  a different order each run: identical end-motif counts gave MDS differing in the last digit,
  and `mds_z` differed run to run (on four real samples, by up to 6e-14 relative). The k-mers are
  now summed in one fixed order. Values move only at that last digit; nothing else changes. It
  had broken every byte-identical comparison between two runs, and PON MDS baselines shared it.

- **One rule matches BAM contigs to the reference, and a wrong reference is refused.** Each place a
  BAM contig met the reference FASTA had its own rule: extract matched names exactly, so a
  `chr1`-named BAM read with a `1`-named FASTA gave every fragment GC 0.0 and nothing was
  corrected; mFSD and the expected-GC builder tried the other spelling after a miss, and that
  fallback **crashed** instead (rust-htslib's `fetch_seq` returns a `Vec` over a null pointer, not
  `Err`, for a name the FASTA lacks: mFSD with `chr1` variants against a `1`-named FASTA, and
  `generate_ref_genome_gc` with `chr`-less regions against a `chr`-named FASTA, both segfaulted).
  `rust/src/contigs.rs` now resolves every BAM contig once, from the BAM header and the FASTA
  index: the exact name first, then the other `chr` spelling, and the lengths must agree.
  - **Refused before any read is processed:** a primary contig (1-22, X, Y) the reference lacks, or
    one whose length differs (another assembly, such as hg38 against hg19, which no name rule can
    see). `chrM` (16,571 bp) and `MT` (16,569 bp) stay apart by length.
  - **Counted, not refused:** fragments on contigs the reference lacks (decoys, alts) or has at
    another length (a non-primary contig such as chrM against rCRS; warned about), in
    `fragments_on_missing_contig`; warned about above 1%. They are left out of the GC
    observations instead of entering the lowest GC bin at 0%. Any failed GC fetch is warned about.
  - The counts are filled when no BED is written too (`krewlyzer motif` reported 0 fragments).
  - extract fetches GC and breakpoint-motif context under the resolved name; mFSD resolves a
    variant's contig against the BAM the same way, and with GC factors but no reference is now an
    error (it ran uncorrected, and the GC-correction guide's own example and the Nextflow module
    did exactly that: both now pass the reference); `generate_ref_genome_gc` errors on a region the reference lacks
    (it skipped it). A reference that cannot be opened is an error in extract (every fragment got
    GC 0.0).
  - This replaces the 50% share at which extract failed, which detected the naming mismatch rather
    than resolving it. A run whose BAM and reference already matched by name, with no fragments on
    contigs the reference lacks, is unaffected.
  - The real-data test fixture (`tests/data/fixtures/test_sample.bam`) named 290 full-length
    contigs against its 2 Mb, one-contig reference, which this now refuses. Its header names only
    that contig; the 2 reads whose mates lay on other contigs are dropped (3,142 remain).

- **The blacklist is applied whatever the contig naming.** Extract compared contig names exactly
  when excluding blacklisted regions. The bundled hg19 blacklist (`hg19-blacklist.v2.bed.gz`, 834
  regions) names contigs `chr1`, while MSK-ACCESS BAMs name them `1`, and Nextflow passes no
  blacklist of its own (`exclude_regions = ''`). So in production the blacklist matched nothing
  and **was never applied**. Extract now matches the blacklist, like target regions, with or
  without a leading `chr`. On four evidence samples (both assays, both sources) it removes 0.70%,
  0.89%, 1.59% and 1.84% of fragments; the removed count equals the fragments overlapping the
  blacklist exactly, in every sample. **Values change for every feature** (the fragment set
  changes), so PONs must be rebuilt.

- **GC correction no longer depends on the output format, and fails loudly.** Panel WPS, every
  TFBS and ATAC table, and gene FSC each looked for a plain `{sample}.correction_factors[.ontarget].tsv`.
  `--output-format parquet`, and `--compress` (the Nextflow default), write `.parquet`/`.tsv.gz`
  and no plain `.tsv`, so in the 0.9.x production cohorts (0.9.2 IGO: 3,158 run directories;
  0.9.0 clinical: 33,104, all without a plain `.tsv`) those features ran **without GC correction**,
  while PON donors (built with TSV forced) were corrected. Gene FSC was never corrected for anyone:
  the factors went to Rust as a three-column temporary TSV that the loader skipped row by row,
  while the log said "Using on-target GC factors".
  - One resolver (`core.gc_assets.resolve_gc_factors`) finds every factor table: beside the BED,
    then the output directory; Parquet, then `.tsv.gz`, then `.tsv`. A static test fails if any
    other module builds a factor filename.
  - Gene FSC takes the table path, so Rust loads it. The Python loader, the dict path and the dead
    `_get_gc_weight` are removed.
  - TSV factors are written at full precision (previously 4 decimals; 43% of factors differed
    from Parquet on a test sample).
  - `CorrectionFactors::load` reads exactly the path it is given, so a stale sibling `.parquet`
    can no longer win. Columns are found by name, and a table with no rows, a missing column or a
    non-finite factor is an **error** at every consumer. A fit with no length bin writes no table.
  - The single-tool `region-entropy` resolves both tables as run-all does, and gains
    `--gc-correct/--no-gc-correct`. Its `--gc-factors` is removed (see Removed).
  - Nextflow tool-level mode passes extract's factor tables to every GC-weighted tool; each used to
    refit factors from the BED with a different algorithm. No tool refits now (see the entry on
    which step fits a GC factor table).
  - `--no-gc-correct` is honoured by these consumers; previously a stale table was applied anyway.
  - `metadata` records which kind of table each population used (`gc_factors_offtarget`,
    `gc_factors_ontarget`, `gc_correction_applied_*`), plus `fragments_on_missing_contig` and
    `gc_fetch_failed`.
  - Extract matches target regions with or without `chr`, as the features already did. (Contigs
    the reference names the other way are resolved, not refused: see the contig entry above.)
  - `build-pon` refuses a donor whose factors are missing, and `--from-outputs` refuses sample
    directories written before this fix. Both apply one rule: a panel donor needs its on-target
    table too (`--from-outputs` checked only off-target, so a panel donor whose on-target fit did
    not run entered the baseline with uncorrected gene FSC).
  - A factor table never outlives the BED it was fitted on: writing a new BED first removes that
    sample's earlier tables in every format. A rerun that fitted nothing,
    or wrote another format, used to reuse the previous run's weights (the resolver prefers
    Parquet) while the metadata recorded the correction as applied.
  - Both loaders require all six documented columns; a table without `length_bin_max` passed
    `validate-gc-factors`.
  - A factor table the run would use must also be readable: an unreadable one stops the run.
    It used to count as found, so gene FSC, panel WPS, TFBS and ATAC each failed on it (each
    failure caught and logged) while the metadata recorded `gc_correction_applied_*=True`.

  **Values change** for panel WPS, TFBS, ATAC and gene FSC in Parquet or compressed runs, so PONs
  must be rebuilt.

- **On a push, the PHI scan covered only the last commit.** The scan base was
  `pull_request.base.sha || 'HEAD~1'`, so for a push it was `HEAD~1`: push
  three linear commits and two went unscanned, with nothing to say so. Merge
  commits happened to work, since `HEAD~1..HEAD` follows the merged side. The
  base is now the branch's previous head (`github.event.before`). Where that is
  not in history -- a new branch reports all zeros, and a force-push can leave
  the old head unreachable -- it falls back to `HEAD~1` with a visible
  warning instead of narrowing silently. Run against this repository with the
  previous head three commits back, the new base covers 8 commits where the
  old one covered 1.

- **WPS protection fractions outside [0, 1], different on every run.** In a
  bin no fragment reached, `prot_frac_nuc` and `prot_frac_tf` were computed as
  `spanning / (spanning + endpoints)` from running sums that should have been
  0.0 but were +-1e-16 of floating-point residue: the difference arrays add a
  GC-weighted fragment at one index and subtract it at another, and those
  weights rarely have an exact binary form. The `> 0.0` guard let the
  residue through, so an empty bin reported a ratio of noise. Across the 228
  samples of the fragment-model test set, 1.3% (XS1) and 5.4% (XS2) of
  `prot_frac_nuc` bins fell outside [0, 1], in every sample, with magnitudes up
  to 2,840; and because the residue depends on the order of parallel additions,
  rerunning the same BAM gave different values. Found by comparing two runs of
  the same inputs. The running sums now snap residue to exactly zero where they
  are integrated, and a bin no fragment reaches reports NaN -- 0/0 is not a
  protection fraction, and 0.0 would read as "nothing protected" -- so every
  value is in [0, 1] or NaN (`null` in `features.json`). Its WPS stays 0.0, a true zero. `validate-output` now
  reduces list columns with a mean of their non-NaN values: with a plain mean
  one NaN bin made the whole row NaN, every sample hashed alike, and a column
  that varies would have been reported as constant across the cohort. Fingerprints are now
  version 3, and `validate-cohort` refuses the version-2 fingerprints written before this
  change (`FINGERPRINT.UNREADABLE`): their list signatures used the plain mean. The same residue had made 8.0% (XS1) and 17.1% (XS2) of `wps_nuc`
  bins tiny non-zero values instead of 0.0. The PON's WPS baseline reads
  `wps_nuc` and `wps_tf`, but no z-score moves measurably: where the donors
  held only residue, the spread was already below the baseline's floor and
  reported as unmeasurable. The columns in `WPS.parquet` and `features.json`
  change. On panel data most bins are empty: on an XS2 sample
  `prot_frac_nuc` is NaN in 61% of bins and `prot_frac_tf` in 99.5%, so a
  plain mean of either vector is NaN; the examples in the output docs now use
  NaN-aware means. The contract declares `prot_frac_tf` mostly empty with a
  new `sparse_reason` (below).

- **`validate-output` would have reported a mostly-empty column as degenerate.**
  It fingerprints every row it reads of each sample, and a column that is NaN almost
  everywhere gives every sample the same all-NaN fingerprint -- "identical in
  every sample", an error, for `prot_frac_tf` behaving exactly as it should.
  A `ColumnRule` can now carry a written `sparse_reason`, like
  `constant_reason`: the gate then judges the column only on samples whose
  rows it read have a value, and reports a SKIP quoting the reason, never a
  pass, when none do. A column without one is unchanged: all-NaN everywhere is
  still an error. The SKIP excuses only the declared column: where no
  TF-length fragment reaches the rows read, `wps_tf` is exactly 0.0 there and
  is still reported as degenerate and flat.

- **WPS placed every fragment one base right of where it is (#83).** The
  anchor window is 0-based -- the anchor is at index 1000 of 2001 -- but the
  fragment start was converted to 1-based (`start + 1`) before being made
  relative to it. Coverage lost each fragment's first base, the spanning term
  sat one base right, and both endpoint windows were one base narrow. There is
  now one stated convention, in `accumulate_fragment`: fragments are
  `[start, end)` as in the BED, and the protection window at `x` is the
  `2p + 1` bases `[x − p, x + p]`. The tests assert two properties that hold
  under any convention -- a fragment of *L* bases adds exactly *L* bases of
  coverage, and its contribution is mirror-symmetric about its midpoint --
  and the shipped code failed both. End to end, `local_depth` on the
  integration fixture moves from 2200/2001 to 2220/2001.

  The Alu background (`WpsBackgroundConsumer`) had the same convention mix
  and is fixed with it. The docs quoted the windows as 120 and 16 bp; a window
  symmetric about one base has an odd width, so they are 121 and 17 bases
  (`p` = 60 and 8, now in the claims registry).

  Binning had the same problem one step later. Bins were cut by array index
  and minus-strand bins reversed afterwards, which reflects a 2001-base window
  about index 999.5 while the anchor is at 1000 -- so minus-strand profiles
  were mirrored about a point one base from plus-strand ones. Bins are now
  measured from the anchor base and minus-strand regions are reflected about
  it before binning; a test bins a profile and its mirror image on opposite
  strands and requires identical vectors. In a window truncated by a
  chromosome start the anchor used to land outside its bin and the bins past
  the array kept their initial `0.0`, a reading where nothing was read; they
  are now NaN, and smoothing reads each run of
  bins with a value on its own: the 11-bin filter does not skip NaN, and
  smoothing the whole vector made the five measured bins beside them NaN too.
  The PON builder fitted the shape baseline with a correlation of its own that
  summed every bin, so those NaN bins made every donor's correlation NaN and
  the anchor lost its shape baseline; it now uses the scorer's correlation,
  over the bins finite in both, so a sample is scored by the statistic its
  baseline holds.

  The lookup that offers fragments to an anchor reaches as far as an endpoint
  window does under this convention: 60 bases past either end of the window.

  **Changes WPS feature values**, so the release that ships this must raise
  `MIN_PON_VERSION` and rebuild every bundled PON; until then a 0.9.x PON loads
  and scores the new WPS against baselines built the old way.
  `test_a_release_after_the_wps_convention_change_raises_the_floor` fails the
  version bump until the floor moves past the last release with the old
  convention. Raising it is the constant and its `pon.min_version` claim: the
  tests that stand a model in for a current PON stamp it with the floor, where
  they pinned `0.9.0` and would have failed once it moved. The floor guards one
  direction only: a release before it accepts a PON built by one after it and
  scores its own WPS against that PON with no error, so a rollback past it
  needs that release's PONs too, wherever they are read from -- a path, the
  pipeline's assets or `KREWLYZER_DATA_DIR` -- or PON scoring skipped
  (`--skip-pon`, or `--skip_pon` in the pipeline; release guide, Phase 2.8).

- **The `features.json` docs give each WPS field the shape it is written in.** `wps_nuc`, `wps_tf`,
  `wps_nuc_z` and both `prot_frac_*` hold one array per region, one value per bin, in `wps` and
  in each `wps_panel` record; the docs showed one number per region. `wps_nuc_z` is `null` in
  place of the array for a region with no usable baseline. They also listed
  `wps_*_smooth`, `wps_*_mean` and `wps_tf_z`, which nothing writes.

- **The Linux build, which stopped compiling when `ubuntu-latest` became
  ubuntu-26.04.** That image ships clang/libclang 21, and `rust-htslib`
  enables `hts-sys/bindgen` unconditionally, so every build regenerates
  htslib's FFI bindings against the host libclang. The bindgen pinned by
  `hts-sys 2.2.0` (0.69.5) predates libclang 21 and, rather than failing,
  emitted *opaque* structs -- so the error landed in rust-htslib's own source
  as `no field 'n_targets' on type 'sam_hdr_t' ... available field is:
  '_address'`. `hts-sys 2.2.1` moves bindgen to 0.72.1; this is a
  `rust/Cargo.lock` change only. Both hts-sys releases vendor htslib 1.19.1
  byte-identically, with the same feature set, so no C library, API or
  generated-binding semantics change.

  Three jobs built on an `ubuntu-latest` host and so all three were broken,
  including `release.yml`'s "Build package" step -- a release would have
  failed. The break went unnoticed for ~3 months because the last Linux run
  was 2026-08-26: `test.yml` has `paths-ignore` for `docs/**` and `*.md`, and
  `cargo test` runs on macOS, where the Apple-toolchain libclang still parsed
  the headers under bindgen 0.69 (verified locally against Apple clang 21.0.0,
  which is not upstream LLVM 21). The toolchain coupling and this failure
  signature are now recorded at the dependency and in
  `.agents/rules/development.md`.

- **`local_depth` reported coverage at the window's last base divided by the
  window length, not mean coverage.** `cov_long`/`cov_short` are difference
  arrays — `add_range` writes `+w` at a fragment's start and `-w` one past its
  end — so the running sum over positions is the coverage *at* that position,
  and a mean needs the sum of those running sums. The per-base path in
  `rust/src/wps.rs` already did that (`total_cov += curr_cov_long +
  curr_cov_short`). The binned path, which writes the Parquet product, kept only
  the running value and divided *it* by the length.

  Every fragment that closes before the window ends telescopes out of that
  value, so what survived was floating-point residue of arbitrary sign.
  Measured on 10 samples from each of four cohorts — patient and PON donor,
  both assays, both variants — the column was **negative on 22–42% of region
  rows** and below `1e-9` on 44–82%, with medians around `1e-17`. Fewer than 1%
  of rows carried a value a reader would recognise as a depth. Multiplying back
  by the window length recovered plausible per-base coverage (an xs2 maximum of
  29.95 becomes 59,900 reads at one base), which is what confirmed the
  mechanism.

  The same expression guarded region emptiness: `if curr_cov == 0.0 { return
  None }`, under a comment reading "Skip empty regions (no coverage)". The
  quantity tested was the final base's coverage, so a region whose fragments all
  closed early was discarded whenever that cancellation landed on exactly zero —
  an exact float comparison on an accumulated sum, the same class of defect as
  the `sd > 0.0` checks removed in 0.9.0. This is **reproducible**: the new
  end-to-end test drives the CLI over an anchor whose 20 fragments all close
  early, and with the old reading restored the region is dropped and the table
  comes back empty. It went unseen on real cohorts only because dense libraries
  usually leave something open at the window's final base.

  `docs/reference/output-files.md` has documented the column as "Mean coverage
  at the anchor" throughout, and `validate/contract.py` declares it
  `Vary.BOTH` — which it passed, because it did vary. It just varied wrongly.
  Another case of invariant #1's limit: anti-degeneracy catches constants, not
  nonsense.

  The arithmetic now lives in `RegionAccumulator::total_coverage`, so it is
  testable rather than inline in a parallel closure. Five Rust tests pin it,
  including one that asserts the shipped reading was exactly zero for a
  half-covered window *in the same test* as the corrected total being half the
  length — so reverting the semantics fails it. An end-to-end test in
  `tests/integration/test_wps_cli.py` drives the CLI with fragments that all
  close early and asserts the region survives and reports a non-negative depth,
  because the wrong value reached the Parquet that downstream reads. (#79)

- **The amplitude/depth figures that justify `wps_log_amplitude` were measured
  against that broken column, and are corrected.** The test comment claimed raw
  amplitude correlates +0.512 with `local_depth` and that "the log form drops
  that to -0.036". Re-measured over 12 donors and 4,800 anchors against mean
  coverage recomputed from the fragment BEDs — independent of the column being
  fixed — raw amplitude gives Pearson 0.799 and `ln(1 + range)` gives 0.513,
  with skew falling 13.48 to 3.11.

  So the log form is worth having, but it does not remove the dependence and
  cannot: `ln(1 + x)` is monotone, so it leaves a rank correlation untouched, and
  both forms share Spearman **0.559** with depth. A near-zero coefficient for a
  monotone transform of a depth-correlated quantity describes the scale, not
  independence. The test is renamed from
  `amplitude_is_not_a_coverage_measurement` to
  `the_log_form_compresses_the_depth_dependence`, which is what it actually
  pins; the residual dependence is tracked in #80.

## [0.9.2] - 2026-08-25

### Added

- **A WPS panel-anchor figure.** `.WPS.panel.parquet` was written on every
  panel run and plotted by nothing, so the report showed only the genome-wide
  anchors. On a targeted assay those are two different measurements: one XS2
  sample gave amplitudes of 1.6 (CTCF) and 14.7 (TSS) over 34,851 and 23,671
  genome-wide anchors, against 262 and 199 over the 105 and 61 the panel
  targets. Both are now drawn, from one shared builder, and each legend states
  the anchor count behind its mean.

- **`scripts/lint.sh`** — runs the lint suite at the versions CI runs it.

  CI installs `.[dev]`, so it uses the `==` pins in `pyproject.toml`; a
  developer's shell uses whatever it happens to have. On one machine that was
  black 26.5.1 against a 26.1.0 pin and mypy 2.3.1 against 1.19.1 — and 1.19.1
  reports `[import-untyped]` where 2.3.1 does not, so #71 passed locally and
  failed CI on exactly that. The script reads the pins from `pyproject.toml`
  and runs each tool through `uvx` at that version, keeping one source of
  truth. Without `uvx` it still runs but prints the version it used, since a
  silently different version is the whole problem.

  `tests/unit/test_lint_script_matches_ci.py` asserts it stays faithful — the
  same tools and the same flags as the workflow, versions never hardcoded, no
  pinned tool left unrun. A script trusted to reproduce CI while quietly
  checking less is worse than no script.

- **`pip install 'krewlyzer[all]'`** — every optional capability in one target:
  `[report]` (HTML rendering and charts) plus `psutil`, which sharpens
  available-memory detection. It excludes `[docs]`, `[test]` and `[dev]` on
  purpose; installing the tool should not deliver mkdocs and a linter.

  `tests/unit/test_optional_dependencies.py` comes with it, and is the more
  useful half. It walks the source for imports guarded by `except ImportError`
  and asserts each is declared in some extra — which is the check that was
  missing when `markdown` was imported and declared nowhere. It found `psutil`
  in the same state while being written. It also pins that `[all]` covers every
  runtime extra, and that it covers no contributor tooling.

### Fixed

- **`capture_mask` was computed against one chromosome's baits, for every
  chromosome.** Neither call site in `rust/src/wps.rs` supplied the region's
  chromosome: one hardcoded `0u32` under a comment reading "Simplified - need
  proper chrom_id lookup", the other used `*self.trees.keys().find(|_| true)`,
  an arbitrary key from HashMap iteration order and so not even deterministic.
  Every position on every chromosome was tested against whichever chromosome
  that resolved to.

  Measured on an XS2 sample: of 33 genome-wide anchors flagged as captured,
  **all 33** overlapped a chr1 bait while only the 9 that were themselves on
  chr1 overlapped a bait on their own chromosome — of the 24 elsewhere, zero
  did. In the panel table all 5 flagged anchors were on chr1, and all 5 chr1
  anchors were flagged. The mask produced both false negatives (real on-bait
  positions elsewhere marked unreliable) and false positives (off-bait
  positions colliding with a chr1 bait).

  `BaitMask` is now keyed by normalised chromosome name instead of a numeric
  id, which deletes the lookup both callers were getting wrong rather than
  fixing it in two places. Four Rust tests cover it, with baits at
  deliberately colliding coordinates on different chromosomes; two fail
  against the old behaviour.

  **Outputs produced before this fix carry the wrong mask.** No feature value
  is affected — nothing else read the column — but any bait-coverage figure
  derived from it understates real coverage for anchors off chr1. Re-run WPS
  to correct it.

  The bait-coverage line described in the next entry is computed from this
  column, so on pre-fix outputs it reports the wrong figure.

- **WPS figures plotted bin index but labelled the axis "bp".** Every WPS
  profile is 200 bins of 10 bp over a 2000 bp window (`rust/src/wps.rs`), and
  all three panels used the bin number directly as the x value. Distances read
  ten times too small: a TSS dip at bin +15 appeared at "+15 bp" when it is
  +150, and the ±1000 bp window appeared as ±100. Nothing was miscomputed — the
  curves match the Parquet exactly — which is why it survived: the figure was
  wrong only in a way a reader takes at face value. `WPS_BIN_BP` is pinned in
  `validate/claims.py` against `NUM_BINS` and `WINDOW_SIZE`, so changing the
  window fails a test rather than silently rescaling every WPS axis again.

- **WPS figures did not say how much of the profile the assay captured.**
  `capture_mask` marks bins inside a bait and away from its edges, and nothing
  in the Python package read it — not the plots, not validation. On a targeted
  panel the genome-wide anchors are almost entirely off-bait: one XS2 sample
  had **506 captured bins of 11,704,400**. The profile is real, and off-target
  coverage genuinely carries fragmentomic signal, but a clean chromatin curve
  invites a reading it cannot support.

  Both anchor panels now carry a ±1 SEM band and report bait coverage per
  *anchor* as well as per bin. The band is the honest way to convey what a
  mean is worth: a profile over 34,851 anchors and one over 105 are otherwise
  drawn identically, and on one sample the genome-wide CTCF band is 26% of the
  curve's own amplitude while TSS's is 6%. That says "noise-dominated" without
  the caption having to, which matters because deciding what a measurement
  supports is the downstream consumer's call, not this toolkit's. An earlier
  draft ended the caption "read this as a fragmentomic profile, not a targeted
  measurement" — a usability verdict — and a test now pins that such wording
  stays out.

  Both panels also report bait coverage per *anchor* as well as per bin.
  The bin fraction alone misleads: a WPS window is 2000 bp against baits of
  order 100 bp, so even a perfectly bait-centred anchor captures a small
  minority of its bins — the best anchor on that sample reached 103 of 200 and
  the median among capturing anchors was 7. A low percentage is the expected
  geometry, not a badly chosen anchor set. What the anchor count does separate
  is real: 5 of 166 panel anchors touch a bait against 33 of 58,522
  genome-wide. Counts rather than a bare percentage throughout, because every
  fixed-decimal format renders 0.00432% as "0.00%", which reads as rounding
  rather than as a fact.

- **`describe-output -o page.html` wrote unrendered Markdown.** The file was a
  valid HTML document — doctype, head, styles — whose body was the Markdown
  source escaped into a `<pre>`, so it displayed `##` headings and `|` tables
  as literal text. Nothing said why, and the CLI reported `wrote <path>`.

  `render_html_page` converts the Markdown only when the `markdown` package is
  importable, and `markdown` was declared in **no dependency group at all** —
  not core, not `report`, not `dev`. No install of krewlyzer could satisfy it,
  so every user took the fallback; it worked only where something unrelated
  (mkdocs) had pulled the package in.

  `markdown>=3.4` now sits in the `report` extra, alongside `plotly` — that
  group is human-readable output, which is what both commands produce. The
  fallback also announces itself now, in the page and on the console, matching
  `krewlyzer report`, whose charts each state when plotly is absent rather than
  quietly rendering nothing. Asking for `.html` and getting Markdown is
  confusing precisely because the file *is* HTML; nothing looks wrong except
  the contents.

- **`KREWLYZER_DATA_DIR` is now honoured by every bundled-data lookup, not just
  one.** The README prescribes it for pip installs — the wheel excludes
  `data/` to stay under PyPI's 100 MB limit, so those users keep a separate
  clone and point at it. `AssetManager` honoured it; `get_bundled_gene_bed` and
  `build-gc-reference` did not, and each resolved against the installed
  package instead.

  For a pip user, that meant panel assets loaded correctly while
  `get_bundled_gene_bed` returned `None` — and `None` is not an error here, so
  gene-level FSC and region-MDS were simply absent from the output with only a
  debug-level log to say so. `build-gc-reference` degraded more loudly,
  warning that regions "may include problematic areas", but degraded all the
  same.

  The resolution rule now lives once, in `assets.bundled_data_dir()`. Where the
  variable is set it is the whole answer — resolve there or return nothing,
  never fall back to the bundled copy, matching what `AssetManager` already
  did. A fallback would demote the override to a suggestion and mask a
  misconfigured data clone behind whatever the package happened to ship.

  Nothing caught this because the tests that would have were skipped in CI for
  precisely the same reason: `conftest.DATA_AVAILABLE` asked the dataless
  installed package too. It now resolves the way the runtime does, which puts
  16 previously-skipped tests into every CI run — and they found this on the
  first one.

## [0.9.1] - 2026-08-15

### Added

- **`validate-output --expect`** — reconcile the samples you meant to run
  against the ones that exist. Everything else in the gate validates the
  samples it *finds*, and two failure modes leave nothing to find:

  | | before |
  |---|---|
  | No output directory at all | invisible |
  | Directory exists, no Parquet written | **invisible** — `discover_samples` skips it |
  | Parquet present, no completion marker | ERROR ✓ |

  A job killed between `mkdir` and its first write was indistinguishable from
  one never submitted. At a handful of samples that is obvious; across a
  16,000-sample cohort it is not, and the consumer reads a short cohort without
  knowing it was short.

  Takes a Nextflow samplesheet (using its `sample` column) or a plain list. The
  two absences are reported separately, because an empty directory means the
  job ran and its logs exist while a missing one usually means it was never
  submitted. An unexpected sample is a WARN, not an ERROR — it corrupts
  nothing, but it usually means an identifier that does not round-trip, which
  makes every other count unreliable. A CSV without a `sample` column is an
  error rather than a guess at the first column: reconciling against the wrong
  field reports every sample missing, which reads as a catastrophic run failure
  instead of a malformed input.

  The summary table shows counts; the `--json-report` names every affected
  sample, which is the split that keeps it readable at cohort scale.

- **A check that a release actually published.** Every other gate verifies the
  repository; nothing asked the registries whether the release landed. 0.9.0
  passed every workflow while the docs site served 0.8.3 and no GitHub Release
  existed — both invisible, because green CI only means the configured steps
  ran, not that the steps you need exist.

  `scripts/check_release_artifacts.py` compares the newest tag against PyPI,
  GHCR, the docs `stable` alias, and the Release object. It runs weekly, and
  after the `Release` workflow finishes via `workflow_run` — not a tag trigger
  with a `sleep`, which would idle a runner for 40 minutes and cry wolf
  whenever publishing ran long. The weekly schedule is the load-bearing one: a
  post-release check alone would not have caught the docs, because that deploy
  had been deleted three weeks *before* 0.9.0.

  Three exit codes, because "could not reach the registry" is not "in sync":
  0 matches, 1 stale, 2 unreachable. A network failure reported as success is
  the silent pass the whole script exists to prevent.

- **`check_phi_guard.sh` assertion 6** — every tracked hook exists, matches the
  staged version, and `pre-push` still delegates to git-lfs. Compared against
  the index rather than `HEAD`, so a deliberate edit passes while an
  out-of-band overwrite fails.

- **A stale-extension warning at pytest session start.** Python imports whatever
  `maturin develop` built last, so after a `rust/src/` change the suite tests the
  previous binary — passing, and proving nothing. In `conftest.py` rather than a
  per-tool hook so it fires for a human, for CI, and for any agent. A warning
  and never a failure: the comparison is mtime-based and `git checkout` rewrites
  mtimes, so a branch switch can trip it.

- **`release.yml` now creates the GitHub Release**, using the CHANGELOG section
  for the tag as the body. Until now the Releases page was hand-maintained,
  which is why 0.9.0's tag went green with nothing on it. A missing section
  fails the step; a section over 60,000 characters is cut at a heading boundary
  and linked (0.9.0's was 103,376 against GitHub's 125,000 limit).

- **`MIN_PON_VERSION` and `KREWLYZER_ALLOW_OLD_PON` pinned in the claims
  registry**, now that three documents quote them.

### Changed

- **FILTER_MAF no longer runs once per sample when the MAF is shared.** It
  scanned the entire cohort MAF, line by line in Python, to extract one
  sample's rows — so a 16,552-sample run performed 16,552 full scans of the
  same file, each as its own SLURM job whose scheduling overhead exceeded the
  work it did. `maxForks queue_size.intdiv(2)` then reserved **250 of 500
  slots** for it, upstream of RUNALL, so the opening wave of a run was nothing
  but MAF filtering and no real work could start. This was the observed queue
  clog on the 0.8.3 cohort.

  The new `SPLIT_MAF` does one pass per distinct MAF: **1 job instead of
  16,552**, and the whole queue freed for RUNALL.

  Batching keys on **(maf, single_sample)**, not the MAF alone — grouping a
  pass-through sample with a filtered one would apply a single mode to both and
  silently corrupt one. A sheet with per-sample MAFs yields one task each and
  behaves exactly as before; samples with no MAF keep FILTER_MAF and its
  header-only placeholder.

  Every requested sample gets a file, including those with zero matching
  variants, and `SPLIT_MAF` exits non-zero if it wrote a short set. A sample
  with no file would be dropped by the caller's re-pairing and RUNALL would
  never run for it — silent cohort loss reintroduced one stage earlier than
  `--expect` can see it. The metas ride through the process so re-pairing is a
  `map`, preserving the join-free streaming this workflow is built around.
- **Reverted the RUNALL retry ladder added moments earlier in this cycle.** It
  was built on the claim that the pipeline had no retry policy. That claim was
  wrong: `queue`, `errorStrategy` and `maxRetries` come from the institutional
  config `-profile iris` loads over HTTPS at parse time, so they appear nowhere
  in this repository and a `grep` finds nothing. iris sets `maxRetries = 3`,
  retries any failure, falls back to `ignore`, and selects the partition with a
  closure honouring `--isolated` and `--partition`.

  Because `withName` outranks a generic `process` block, the ladder silently
  replaced all of that — cutting retries from 3 to 1, ignoring `--partition`
  and `--isolated`, and pinning attempt 1 to the smaller of two partitions. The
  `task.attempt` ramps it claimed to revive had been live all along.

  The pre-existing behaviour is better and needs no queue names: a growing time
  request makes SLURM pick the partition, since attempt 2's 4h no longer fits a
  3h queue.

  `tests/unit/test_runall_resources.py` now pins the *absence* of `queue`,
  `errorStrategy` and `maxRetries` from that block, so the next reader who
  greps, finds nothing and "fixes" it lands on the explanation instead.
- **`check_phi_guard.sh` runs in 2.3s instead of ~100s.** `git archive` applies
  the smudge filter, so assertion 1 was unpacking and scanning 660 MB of
  parquet, gzipped BED and FASTA (75s), and assertion 5 grepped the same
  binaries for `/Users/` (13s). `GIT_LFS_SKIP_SMUDGE` exports the 132-byte
  pointers instead, and assertion 5 skips LFS paths. This gives up scanning
  inside LFS payloads: accepted, because they are machine-built compressed
  reference data where a plaintext regex could never have matched.

- **Release guide Phase 5 merges `main` into `develop`**, not the release branch.
  The old form left each branch holding a merge commit the other lacked, so
  `main` sat permanently one ahead; merging `main` makes it an ancestor and
  `git merge-base --is-ancestor main develop` becomes a valid post-release check.

- **The gates table in `AGENTS.md` has a "Read first" column.** `.agents/rules/`
  was described as read "on demand" with nothing creating demand, so those files
  went unopened for a whole release.

### Fixed

- **A 16,552-sample run produced zero samples.** Three faults compounded:

  1. **SPLIT_MAF interpolated the sample ids into its script.** Nextflow strips
     a script block's common indentation *after* interpolating, so 16,552
     zero-indent id lines left no common prefix, nothing was stripped, and
     python saw `    import os` on line 2. `.command.sh` was 16,648 lines: 96
     of code, 16,552 of ids. Exit 1. The ids are now a **staged file** — a
     filename is one token and cannot defeat the dedent at any cohort size.
  2. **Retries could not submit.** The scheduler runs `EnforcePartLimits=ALL`,
     where a partition list enforces the *intersection* of limits and offers
     the union of nodes. `2.h * task.attempt` asked 4h on attempt 2 against a
     list containing a 3h partition and was refused — *"Requested time limit is
     invalid"* — not rerouted. New `--long_partition` sends retries to a
     partition whose limit covers the grown request.
  3. **`ignore` on a fan-in step lost everything.** SPLIT_MAF is one task for
     the whole cohort, so ignoring it left RUNALL with no input and the run
     completed having done nothing. It is now `terminate`: a fan-in failure
     stops the run in ninety seconds instead of after the queue drains.

  The unit tests could not have caught (1): the harness dedents *before*
  substituting, Nextflow does the reverse, so it tested well-formed Python while
  production shipped broken. The stub run could not either — its ids are joined
  with spaces, one line, nothing to defeat. `test_module_interpolations.py` now
  refuses any newline-joined value in a `.nf`.

- **Nextflow 26.04 could not parse `nextflow.config` at all.** The nf-core
  `try { includeConfig } catch` idiom is rejected outright — *"Try-catch blocks
  cannot be mixed with config statements"* — so the pipeline refused to start.
  25.10.3 accepted the same file, which is how it went unnoticed: the only
  signal was a version nobody had run. Replaced with the ternary nf-core moved
  to, which is why their own configs already parse under 26.

  The behaviour change is the better half. The old `catch` swallowed **any**
  failure, so a transient network blip left the run going with no institutional
  config — no `process_single` label, no queue closure honouring
  `--isolated`/`--partition`, no `maxRetries` — and three processes silently
  falling back to 8 CPU / 32 GB / 24h, a request a short partition refuses at
  submission. A whole run's resource policy changed, reported as one line of
  stderr. Skipping now requires the operator to set `NXF_OFFLINE`.

  `tests/unit/test_nextflow_config_parses_on_26.py` pins the construct. It is
  not a parser and cannot claim the file is 26-clean — the parser stops at the
  first error, so more may sit behind any given one. Only a real
  `NXF_VER=26.04.6 ... -stub-run` can establish that.

- **SPLIT_MAF's stub block still referenced the pre-rename input.** Its input
  became `metas` so the metas could ride through and the caller could re-pair
  with a `map` instead of a `join`; the script block and tag were updated and
  the `stub:` block was not. Groovy resolves `${...}` at task runtime, so the
  file parsed, every unit test passed, and `nextflow -stub-run` failed
  immediately with `No such variable: sample_ids`.

  `tests/unit/test_module_interpolations.py` now asserts, for every module,
  that the stub block references no name absent from its inputs and script —
  which is exactly the shape of a rename applied to one block and not the
  other. Written as a subset comparison between the two blocks rather than a
  declaration check: parsing Nextflow's input syntax precisely (`path(x)`, bare
  `path x`, multi-element tuples) produced false positives on seven modules,
  and a test that cries wolf is worse than no test.

- **The Nextflow pipeline reported itself as 0.8.3.** `manifest.version` sat at
  the previous release through all of 0.9.0. Nothing functional depended on it,
  which is why it drifted — but Nextflow writes it into every execution report,
  trace file and Tower entry, so a 16,000-sample cohort would have been labelled
  0.8.3 in its own provenance while running 0.9.0 containers.

  The Phase 2 version bump is a `sed` over container tags in the modules and
  never matched this line. The release guide compounded it by listing
  `nextflow.config` under "container tag" — there is no container pin in that
  file at all. Both corrected, and `tests/unit/test_nextflow_version.py` now
  pins `manifest.version` and every module container tag to `__version__`.

  The container half matters more than the manifest: a stale pin there does not
  mislabel a run, it executes the previous release's defects under this
  version's name.

- **The documentation site stopped publishing on 2026-07-31 and nobody noticed
  for a whole release.** `ba13fd4` (#32) replaced the docs workflow with the
  aggregate check alone, dropping the `mike` deploys and the strict build with
  it. Nothing has published since: `stable` still served **0.8.3** — the
  documentation for the release whose defects 0.9.0 exists to fix — and `dev`
  froze at the same date. Tagging 0.9.0 did not help, because the old workflow
  only deployed on pushes to `main`/`develop`, never on tags.

  Restored, with three changes. **A tag publishes `stable`**, not a push to
  `main`: the tag is the authoritative "released" signal, and hanging it on a
  `main` push is what let PyPI and the container ship while the site sat still.
  **No `paths` filter on push**, because GitHub requires the ref filter and the
  path filter to both match, so `tags: ['*']` beside `paths:` would drop any tag
  whose commits missed `docs/`. And **`workflow_dispatch` takes a version**, so
  0.9.0 can be backfilled without re-tagging.

  `mkdocs build --strict` returns as a PR check. Its absence is why three links
  to non-existent anchors survived into the release.

- **Git LFS had silently disabled the PHI guard.** `git lfs install` writes its
  hooks into `core.hooksPath` — `.githooks/` here — and only declines when it
  recognises the hook already present. Checking out a commit predating
  `.githooks/` removes the hooks, and the next LFS command installs a three-line
  `pre-push` stub in their place. That happened during the 0.9.0 release:
  `pre-commit` was gone and `pre-push` was the stub, so nothing scanned staged
  content for patient identifiers, and nothing reported it.

  `pre-push` now reads the ref list once and delegates to `git lfs pre-push`
  after its own checks pass, so LFS never needs to install anything and the two
  cannot clobber each other. The three LFS hooks are tracked for the same
  reason. A side effect: `git push` uploads LFS objects by itself again, rather
  than needing a separate `git lfs push --all`.

- **The version guard hardcoded `0.9.0`** in one of its two messages instead of
  formatting `MIN_PON_VERSION`, so raising the floor would have left that branch
  naming the old one.

- **Three documentation links pointed at anchors that never existed**, including
  one whose target is an `!!! note` admonition, which generates no anchor at all.

### Documentation

- **The PON version guard is in the README.** 0.9.0 refuses any PON built below
  the floor — the first thing an upgrading user with a self-built model meets —
  and neither the refusal nor its escape hatch was documented there.

- **`build-pon --from-outputs` is in the README and `pon-models.md`**, not just
  the developer guide. It turns a ~15h build into minutes and is how all four
  bundled models were rebuilt for 0.9.0. Both examples previously shown for it
  used a `--pon-variant` flag that `build-pon` does not have.

- **`BreakPointMotif`** added to the README feature table.

## [0.9.0] - 2026-08-11

### Added

- **The four GRCh37 PONs re-aggregated with the σ fix and the breakpoint
  blocks**, and stamped 0.9.0. Rebuilt via `--from-outputs` from the same
  `run-all` directories, so all four cohort digests are unchanged —
  `1e7158a60f3e3ca7`, `a0fed96df4c948ae`, `5c8c873ec1def225`,
  `655a5962b075cea2` — and 22 blocks become 24.

  The rebuild is provably a NaN-ing of residue and nothing else. Against the
  previous build: identical anchor sets, **bit-identical means**, **bit-identical
  σ at all 24.7 M surviving positions**, 1,177,647 positions newly NaN whose old
  σ topped out at 7.9 × 10⁻¹³, and **zero** positions newly finite.

  Residue σ falls to zero in three models and to 2 positions of 15.8 M in
  `xs2.all_unique` (σ 2.2 × 10⁻⁷ against a mean of 9.7 × 10⁻⁸ — the same
  phenomenon two decades above the 10⁻⁹ floor, left rather than chased with a
  reactive threshold change).

  `validate-pon` passes all four with **zero findings** — the first clean pass.
  On a real XS1 plasma sample, `BreakPointMotif` median |z| falls from 5.85 to
  **2.36**, max from 159 to 8.5, and motifs beyond |z| = 10 from 70 to **none**,
  putting it alongside `EndMotif` at 1.82 rather than 3× worse.

- **The product now records what produced it.** `{sample}.metadata.parquet` —
  the consumer's completion marker — gains five columns:
  `krewlyzer_version`, `pon_applied`, `pon_model`, `pon_cohort_digest` and
  `pon_krewlyzer_version`.

  The version *was* recorded, in `{sample}.features.json`, which invariant #2
  says downstream never reads. So the one fact needed to tell two runs apart
  lived precisely where the product ignores it. That mattered the moment this
  release changed what several columns mean: given a results directory there
  was no way to answer *was this produced before or after the FSD bin fix?*
  except by re-running it.

  `pon_model` is the **basename** only. The full path would put the operator's
  home directory into a shipped table.

  Stamped by `run_features`, so a single-feature CLI run records the same
  provenance as `run-all` (invariant #6), and stamped from `pon_for_zscore`
  rather than `pon` — a model loaded but withheld by `--skip-pon` scored
  nothing, and recording it as applied would be a lie about the columns present.

- **`validate-output` requires the PON-derived columns when, and only when, a
  PON was applied.** The contract declared none of them, so the seven WPS
  columns and FSD's `pon_stability` could vanish entirely and the gate would
  pass — which is exactly what happened twice in this release. They cannot be
  required unconditionally, because `--skip-pon`, no PON, and a PON the version
  guard refused are all legitimately unscored; `pon_applied` above is what
  tells the cases apart.

  A directory with no `pon_applied` at all was written by a build older than
  0.9.0, and is reported rather than assumed either way.

- **`no_collided_columns` in `validate-output`** — a `.1`-suffixed or repeated
  column name means a frame collision was written to disk, and no reader can
  tell which copy is current. Generic and universal: it runs on every table, so
  the next step that appends instead of replacing is caught without anyone
  thinking to look for it. It would have found the FSD duplication above
  unprompted.

- **`load_pon_model` refuses a PON older than 0.9.0.** Recording
  `krewlyzer_version` was only half a guard: `stamp-pon` writes it and
  `validate-pon` flags it missing, but nothing stopped a run scoring against a
  model built before the meaning changed — a fabricated `wps_background`, six
  floored σ, a region-MDS fitted over 65–400 bp while samples are measured over
  65–1000 bp. Every z-score against such a model is wrong in a way no schema
  check can see, because the columns are present and finite.

  Refusing, not warning. A warning in a log nobody reads is not a guard, and a
  plausible wrong number is the failure this release exists to remove. Set
  `KREWLYZER_ALLOW_OLD_PON=1` to override deliberately — without a documented
  way out, someone edits the parquet instead and the version stops meaning
  anything.

  Writing it exposed two holes it would otherwise not have covered:

  - `motif` and `region-mds` called `PonModel.load` directly, so those
    subcommands would have scored against a model `run-all` refuses —
    invariant #6. Both now use the guarded loader, and a test forbids any
    other caller.
  - The Rust scorers take a parquet *path* and read it themselves, and that
    path was set regardless of whether the Python load succeeded. A refused
    PON still reached FSD, WPS, OCF and region entropy: the Python half
    stopped and the Rust half carried on.

  The floor is a tuple, `(0, 9, 0)`, not a string — it is a compatibility
  floor, not the package version, and stays put at krewlyzer 1.5.0.

- **The 0.9.0 GRCh37 PONs.** All four rebuilt from `run-all` output via
  `--from-outputs`, and the first to pass `validate-pon` with **zero findings**:
  no fabricated baseline, no non-positive σ, every required block present, and
  a cohort digest identifying what each was built from.

  `test_the_gate_rejects_the_currently_shipped_models` has flipped to
  `test_the_shipped_models_pass_their_own_gate`. Its original docstring said
  that flip would be the acceptance record for the rebuild; this is it. Two
  further assertions join it: every shipped model records its provenance, and
  no two share a `wps_background` — the byte-identical baseline across four
  models is the defect that started this release.

- **`plausible_z_scores` in `validate-output`** — a z-score above 100 is a
  near-zero divisor, not biology. Every fabricated-σ defect in 0.9.0 produced
  *plausible* numbers and survived every schema check; this catches the
  opposite failure, where σ is so small the z explodes, which no schema notices
  either because the column is present, typed and finite.

  Runs on every table rather than a listed few, so a new output cannot opt out
  by omission, and its columns are read even where the contract does not
  declare them. Covers vector z columns element-wise — `wps_nuc_z` carries 200
  values per row, and a per-position σ is exactly where a near-zero divisor
  hides. For scale: real WPS z-scores against these models reach 6.7, with
  nothing above 10 across 6.9M positions.

- **`scripts/check_pon_env.py`** — behavioural probes that answer "does this
  install actually have the PON fixes?". `--version` reports the previous
  release until the bump, and a CLI flag only proves the *Python* side is
  current; neither can see a stale compiled extension, and `git pull` does not
  rebuild one. Each probe drives the real backend on input whose correct answer
  is known, and fails with the remedy. Run it before any PON build.

- **`validate-pon` checks a packing list.** It read the blocks present in the
  file and skipped the rest, so a block that vanished entirely was invisible to
  every check — indistinguishable from one never expected. Demonstrated on the
  real xs2 model: deleting `region_mds`, or `fsc_gene_baseline`, or almost
  every baseline at once, produced an identical finding list each time.

  That is the hole `region_mds` fell through when a Rust reader was handed a
  format it could not parse. New findings: `PON.BLOCK_MISSING` for a core block
  and `PON.BLOCK_MISSING_BAM_ONLY` for one that needs BAM input.

  `fsd_baseline` and `gc_bias` also join the σ checks. Their σ lives in per-bin
  columns rather than one `*_std`, which is why they were skipped — but both
  are applied, and a degenerate `gc_bias` reaches every FSC log-ratio.

- **`input_kind` in PON provenance** — `"bam"`, `"bed"`, `"mixed"` or
  `"outputs"`. `mds_baseline` and `region_mds` need a BAM, so their absence is
  legitimate for a fragment-BED cohort and a defect for a BAM one; without this
  the gate could only warn either way. Models built before it record nothing
  and still warn.

- **`scripts/build_pon_array.sh`** — one SLURM task per sample, feeding
  `build-pon --from-outputs`. Extraction across a cohort is embarrassingly
  parallel and the cluster already has a scheduler for it, so doing it four at
  a time inside one process leaves most of the machine idle:

  | route | 47 samples |
  |---|---:|
  | in-process, 4 parallel (`build_pon.sh`) | ~15.5 h |
  | in-process, `--parallel-samples 0` | ~6.2 h |
  | this array, 12 concurrent | ~5.9 h |
  | this array, unthrottled | ~1.5 h |

  Nextflow would fan out the same way, but every module pins
  `krewlyzer:0.8.3` and the SLURM profile enables singularity — a run today
  would silently execute 0.8.3 and reproduce the defects 0.9.0 removes. That
  needs a 0.9.0 container, which needs the release, which needs this PON. An
  sbatch array needs neither. `--from-outputs` will accept Nextflow's output
  unchanged once a container exists; it is the same layout.

  A finished sample is skipped on resubmission, keyed on the same last-written
  marker `--from-outputs` checks, so a partial directory is never mistaken for
  a complete one. `SAMPLE_LIST` is required rather than derived, as in
  `build_pon.sh`, and a task index past the end of the list is refused —
  a short array would otherwise build a quietly smaller cohort.

- **`krewlyzer build-pon --from-outputs DIR`** — build a PON by aggregating
  per-sample `run-all` output directories, reading only files. No BAM is
  opened.

  The in-process builder re-runs feature extraction itself, four samples at a
  time on one node: 55–97 minutes per sample, roughly 15 hours for a
  47-sample cohort. `run-all` already computes every one of those features, and
  its output directory is a strict superset of what the builder consumes. Every
  defect found in the 0.9.0 models so far has been in *aggregation*, not
  extraction — so each one cost a full rebuild to re-check. Re-aggregating now
  costs minutes.

  Both routes stay and converge on the same collectors, so neither can drift
  into producing a model the other cannot read. `SAMPLE_LIST` and
  `--from-outputs` are mutually exclusive: accepting both would leave it
  ambiguous which cohort the digest describes.

  A directory is aggregated only if it holds the *last* file its pipeline
  writes (`MDS.gene`) plus the inputs no baseline can do without. An incomplete
  directory is named and stops the build unless `--allow-failures` is given —
  silently aggregating a half-written one makes the cohort smaller than its own
  metadata claims.

  One difference is unavoidable: `EndMotif` stores frequencies rounded to six
  decimals, while the in-process path keeps them unrounded in memory. At a
  typical k-mer frequency of 0.0039 against a cross-donor σ of 2.7e-4, that is
  0.37% of σ — the two routes agree on σ to within 0.08% and on z to within
  about 0.002. Since Parquet is the product and the product is what rounds,
  that is the precision that actually exists.

  **A 0.8.3 output directory cannot seed the `wps_background` block.** It
  predates `nrl_at_band_limit`, and without that flag there is no way to tell a
  repeat length from the edge of the window it was searched in. The refusal
  says so. Every other block builds from 0.8.3 output.

- **`krewlyzer stamp-pon`** — records the release a built PON ships with.

  A PON is built from `develop`, where the version still reads the previous
  release, so the model records that however new the code is. Bumping before a
  four-hour build would fix it at the cost of putting a release number on
  unreleased code; this is the other order — build, then stamp when cutting the
  release. Added to the release guide as Phase 2.7, since the `sed`-based
  version update cannot reach inside a Parquet file.

  Afterwards `krewlyzer_version` means *the release this model is published
  with*, not the code that produced it — which is the definition a
  compatibility guard needs. `build_date` is untouched.

  **It refuses to stamp a model that fails `validate-pon`.** Without that it
  would be the shortest path to laundering: run it on one of the models
  carrying the fabricated `167.0 / 5.0` baseline and it would claim exactly the
  compatibility the guard exists to deny. `PON.NO_VERSION` alone does not
  block, since that is the condition being fixed.

- **`krewlyzer validate-pon`** — gates the reference, not the results.
  `validate-output` checks what a run produced; nothing checked the model
  those results are measured against. Every PON defect fixed in this release
  sat in four shipped files, visible in the file and invisible to every check.

  The load-bearing assertion is the same invariant the output gate enforces one
  level up: **a baseline that cannot vary with its cohort was not fitted to
  one.** A single check that σ differs between groups would have caught the
  fabricated `wps_background` in March.

  Also checks: σ positive and finite, `krewlyzer_version` and `cohort_digest`
  recorded, and every entry backed by ≥ 3 samples. Exit codes match
  `validate-output` — `0` satisfied, `1` violation, `2` structural.

  **All four currently-shipped PONs fail it**, which is the acceptance
  criterion: a gate that passes the models we know are wrong is not a gate. A
  test asserts that failure, and flipping it is the record that the rebuild
  worked.

  Wired into the Nextflow pipeline as `KREWLYZER_VALIDATE_PON`, running once
  per run rather than once per sample. Wired at the same time it was added —
  an unwired module is the defect #34 fixed, and it reads as coverage while
  providing none.

- **PON provenance: `krewlyzer_version`, `cohort_digest`, `cohort_label`.**
  The four models in this repository record `n_samples` and nothing else, so
  none can be reproduced, audited, or compared against a rebuild — and the
  build script that produced them has a stale comment claiming 47 where the
  metadata says 21, so even the integer is uncorroborated.

  The cohort is a **salted, non-reversible digest** of the sample IDs, stable
  across paths and ordering. Two builds from the same cohort match; the digest
  reveals nothing about who is in it. A PON ships in this repository, in the
  Docker image and on PyPI, so it is the last place an identifier may appear
  (invariant #4). `--cohort-label` adds a free-text name for humans.

  Writing is inert: `PonModel.load` reads through `meta.get(key, default)`, so
  unknown keys are ignored and existing models still load unchanged.

- **Per-motif z-scores (`EndMotif.frequency_z`, `BreakPointMotif.frequency_z`).**
  `mds_baseline` carries 625 k-mer means and σ — every 4-mer over ACGTN — and
  nothing read them; the tables shipped `Motif, Frequency` alone, so a shift in
  one motif was invisible unless it moved the whole-sample MDS enough to notice.

  The join is on the motif string, never position: 625 baseline keys against
  256 ACGT motifs in the output. And the sample is put on the baseline's scale
  first — sample frequencies sum to 1.0 across the 256, the baseline's
  expectations for those same 256 sum to **0.972**, with the missing 2.79% in
  the N-containing k-mers the output never reports. Comparing them directly
  biased every z upward: measured on a real sample, median **+0.37** naive
  against **−0.21** corrected.

- **WPS z-scoring — the largest PON baseline, previously read by nothing.**
  `wps_baseline` is ~128k anchors of 200-element mean and σ vectors, roughly
  90% of every PON file, and its only consumer was a log line appending
  `"WPS"` to a list of available components.

  `WPS.parquet` now carries `wps_nuc_z` / `wps_tf_z` (per-position z vectors)
  plus three derived shape quantities with their own z-scores, from a new
  `wps_shape_baseline` block.

  **Measurement drove every choice here, and ruled out the obvious ones:**

  | rejected | why, measured |
  |---|---|
  | mean of z over positions | lag-1 autocorrelation **0.986** — a fragment spans ~167 bp and touches many positions, so such a mean has nothing like σ/√200 precision |
  | max of \|z\| over positions | expected max under pure noise is **2.97**, so \|z\|>2 would flag nearly every anchor |
  | centre-minus-flank amplitude | TSS dips at the centre (−6.8 vs −3.4 flanks), CTCF does the reverse — any fixed window is backwards for one |
  | raw peak-to-trough range | correlates **+0.512** with `local_depth`; `log1p` drops it to −0.036 |
  | raw shape correlation | bounded at 1.0; mean 0.844 σ 0.099 means **302/400 anchors cannot reach +2** — Fisher `arctanh` removes the ceiling |

  **Displacement is measured but deliberately not z-scored.**
  `wps_phase_shift_bp` ships because it is cheap and genuinely non-redundant
  (corr −0.24 and −0.28 with the two scored statistics), but it gets no
  baseline: per-sample mean lag varies by **0.26 bp** against a within-sample
  spread of **8.43**, so there is no whole-sample phasing signal, and per
  anchor the intraclass correlation is **0.479** — about half of any lag is
  noise, optimistically, since that estimate used a baseline containing the
  samples being scored. It is also integer-valued, so on a small cohort its σ
  bottoms out at `std([0,0,0,0,0,1]) = 0.408` and a 1 bp shift scores z = 2.4.

  `wps_phase_at_search_limit` marks anchors where the ±30 search ended on its
  own edge (1.8% measured) — `nrl_at_band_limit` one level down.

- **Per-exon MDS baseline (`region_mds_exon`) and `MDS.exon.mds_z`.**
  `MDS.exon` is the finest localisation krewlyzer produces — 1,006 rows on
  xs2, 1,725 on xs1 — and was the only feature table with no baseline at all,
  so it shipped a raw score with nothing to compare it against.

  Keyed on `(gene, name)`: `name` alone is not unique across genes, and
  coordinates would break whenever the panel BED is regenerated. Aggregated in
  Python like the FSC gene and region baselines rather than adding a second
  Rust entry point for a groupby over ~1.7k rows.

  Measured before building it, which refuted the expected shape: exon data is
  **not** sparse. Every exon appears in every sample of its assay (7/7 xs1,
  19/19 xs2) with a measurable spread, and under 0.25% carry fewer than 10
  fragments. So no sparsity handling was needed — only the same NaN-not-floor
  rule as everywhere else. Verified on the real cohort: 1,006/1,006 xs2 exons
  fitted, median σ 0.0079, none unmeasurable.

  A PON built before 0.9.0 has no such block; `mds_z` is then `NaN` and a line
  says so.

- **`tests/real_data/` — a local cohort gate.** Point
  `KREWLYZER_TEST_CORPUS` at a scored cohort and it runs; leave it unset and it
  skips, so `pytest tests/` stays green and CI never sees it. No cohort data is
  committed, and no patient identifier may appear in a test name, parameter id,
  assertion message or artifact — `sample_label()` gives a non-reversible
  handle where output needs one.

  It exists because every defect the PON audit found needed a cohort to see: a
  single fixture cannot reveal a constant, cannot match a real PON arm, and
  cannot show per-anchor sample support. The unit suite proves a scorer *can*
  run; only a cohort proves it *did*.

  The four PON blocks that are built and consumed by nothing are marked
  `xfail(strict=True)`, so Phase B wiring them turns the test red and forces
  the marker off.

- **`read_exact_table`** in `core/output_utils.py` — reads the given path with
  no sibling resolution, the counterpart to the deliberately parquet-first
  `read_table`.

- **`tests/invariants/test_read_after_write.py`** — pins both readers'
  behaviour and an AST check that no function reads with the resolving reader
  after writing, with a reviewed allowlist that must state why each entry is
  safe. Also fails on a stale allowlist entry, so it cannot rot.

- **`tests/invariants/test_pon_format_parity.py`** — asserts every PON-derived
  column is present, populated and equal across `tsv` / `parquet` / `both`.
  One test that would have caught FSD, FSC gene, FSC region and the entropy
  processor together. `both` is covered explicitly: it leaves a TSV *and* a
  parquet on disk, which is what let the parquet-first reader pick the wrong
  one.

- **FSD was never PON-normalised under `--output-format parquet`.** Under
  `tsv` the bins came out as log2 ratios; under `parquet`, raw counts — same
  column names, no warning either way. **0.9.0 makes parquet the Nextflow
  default**, which would have turned this from affecting nobody into affecting
  every pipeline run.

  Two independent bugs, each sufficient on its own:

  1. The caller guarded on `outputs.fsd.exists()`, where `outputs.fsd` names
     the `.tsv`. The Rust writer honours `--output-format`, so under parquet no
     `.tsv` was ever written and the whole post-processing block — PON
     normalisation included — was skipped. Same class as `b77909e`, missed
     site; now uses `resolve_table_path`.
  2. `_write_fsd_output` read back through `read_table`, which is
     **parquet-first**: given `x.FSD.tsv` it prefers `x.FSD.parquet` — the raw
     table the single-pass writer emitted *before* normalisation. So the
     log-ratios were computed, logged as `41 arms normalized`, and then
     overwritten with the raw counts.

  `FSD PON: no arms matched` is now a warning rather than a debug line: zero
  arms means the output is raw counts wearing the same column names as
  log-ratios, and nothing downstream can tell the difference.

- **The WPS background PON baseline was never fitted.** `pon/build.py` looked
  for columns named `nrl`/`nucleosome_repeat_length` and
  `periodicity`/`period_score`; `WPS_background` writes `nrl_bp` and
  `periodicity_score`. Neither ever matched, so the fallback fired on every
  build and all four shipped PONs carry an identical hardcoded
  `167.0 / 5.0 / 0.0 / 1.0` across all 28 groups — from cohorts of 21 and 47
  samples, logging `28 groups` as though it had fitted them. Combined with the
  0.8.x `nrl_bp ≡ 150.0` degeneracy, **every sample ever produced scored
  `nrl_z = -3.4`**: a constant, moderately extreme z presented as a
  measurement. A missing source column is now fatal.

- **Six σ floors replaced with NaN.** `max(std, 0.001)`, `max(nrl_std, 0.1)`,
  `.max(0.01)` and three siblings do not make a z-score conservative — they
  make it arbitrarily large, because the divisor is a number nothing measured.
  That is `nrl_at_band_limit` one level down: a boundary value reported as a
  result. NaN propagates to an absent z, which is what "we could not measure
  this" should look like. A single-sample WPS anchor previously got σ = 0.1 at
  every position.

- **The WPS baseline had no minimum-sample requirement.** FSC gene and FSC
  region have required ≥3 since they were written; WPS — 141k anchors, the
  largest block by 100× — required nothing, so an anchor seen in one sample
  still produced a baseline. Measured on the shipped models that was 1.6% of
  anchors for all_unique/xs1 and 28.8% for duplex/xs1. Now ≥3, and the count
  skipped is logged.

- **`np.std` → `ddof=1` in the PON baselines.** These are a sample of healthy
  donors, not the population. The population form understates the spread and
  inflates every z built from it — by 2.5% at n=21.

- **`build-pon --keep-sample-outputs DIR`.** Per-sample feature outputs were
  extracted to a temp directory and deleted on completion, so every rebuild
  re-ran extraction over every BAM from scratch (~4 h for 47 samples) and
  leave-one-out calibration would have cost *n* of those. Kept outputs also
  survive a failed build, so the rerun can skip what finished.

- **`_log_baseline_quality`** reports how many entries in a block carry a
  measured spread, warns on those that do not, and warns when every entry
  shares one σ — the signature of a fabricated baseline.

- **`docs/cli/index.md` covers every command**, and two tests keep it that way:
  one cross-checks the registered commands against the reference and the
  README, the other resolves every README documentation link against the pages
  mkdocs actually publishes.

- **`krewlyzer report SAMPLE_DIR -o report.html`** — a single-sample report
  with a cross-axis verdict, 16 charts and the tables behind them. Internal
  use: it contains one patient's measurements, so it is generated on demand
  rather than committed or published. `describe-output` remains the shareable,
  structural view.

  **Verdict.** Four independent axes — fragment size, nuclease cutting, tissue
  shedding, chromatin accessibility — each showing its value, source column and
  direction, summarised as *"N of M assessable axes agree"*. Never a composite
  score: one would hide exactly the disagreement worth seeing. An axis with no
  PON z-score is *not assessable*, never counted as disagreement, because that
  would make a thinner run read as a healthier one.

  **Organised by table, not by chart.** Each section carries one output's
  chart, its **why / how / what**, and its columns together. A chart three
  screens from its data is a chart nobody connects to the data.

  **PON state is first-class.** Without one, every z-score and log-ratio is
  absent — most of the interpretable surface — so the report leads with a
  banner and marks each affected column.

  Sixteen charts across the five-act structure from the output EDA notebooks,
  including three taken from the existing notebook's specialised panels: the
  per-region FSD heatmap, which shows whether the size shift is uniform across
  chromosome arms or concentrated on a few — something the summed density curve
  cannot; the WPS foreground profile around TSS and CTCF anchors; and the GC
  correction curve, since everything GC-corrected downstream is multiplied by
  it.

  Plotly, self-contained (~5.6 MB, no network). The theme follows the docs site,
  with an Auto/Light/Dark toggle that the figures respect. `plotly` is an
  optional `[report]` extra; without it the command still runs and each chart
  states that it is missing.

  Three rules the charts hold to, each learned from a real defect here: a
  constant column is reported as constant rather than drawn as a flat line; no
  threshold is drawn as a cut-off, only labelled literature anchors; and a
  value that means "nothing was observed" is never placed on the measurement
  scale — an mFSD variant with no ALT fragment has `ALT_MeanSize = 0`, and
  plotting `0 − REF` would put a fabricated point at the most tumour-like end
  of the very axis being read. Those variants appear at the origin with their
  own marker, because their absence is itself a finding.

- **`krewlyzer describe-output SAMPLE_DIR`** — says what a sample's output
  files contain, which is the question people ask before "is it correct?".

  Row and column counts, dtypes, value ranges, distinct counts and null counts
  per column, plus total size and which tables are read downstream. Markdown by
  default; `-o report.html` renders a self-contained page.

  Everything is either measured from the file or read from `contract.py`.
  Nothing about the biology is restated — that stays in
  `docs/reference/output-files.md` and is linked — so a table that gains a
  column or stops being consumed changes the report automatically and the two
  cannot disagree.

  Each table carries a one-line **what it measures** and **which way cancer
  moves it**, from a new `validate/meaning.py`. Direction is the point: it
  differs per axis, and getting one backwards is the commonest misreading of
  this output — `MDS` was documented the opposite of its own threshold table
  for a year precisely because no test and no report ever stated one. A test
  requires a direction for every table except `metadata`, which is provenance.

  No thresholds are recorded. Every numeric band examined turned out to be a
  display default or refuted outright: the documented ATAC/TFBS entropy range
  flags a perfectly healthy N(167,30) distribution as abnormal. Directions are
  robust, magnitudes are cohort-specific, and a number in the registry would
  acquire an authority it has not earned — a test enforces their absence.

  **Identifier columns are redacted.** Sample directories here are named for
  the patient and several tables carry the sample id as a *column value*, so
  the first version of this report leaked a real identifier through `Sample`
  and `sample_id` examples even though it was generated from deliberately
  renamed files — the filenames were clean and the contents were not. Knowing a
  column holds an identifier is the useful fact; which one is not, and this
  report is meant to be hosted.

- **`scripts/build_gene_bed.py`, and gene BED assets rebuilt from GENCODE.**
  The bundled gene BEDs could not answer "which exon is first". The panel
  assets (`xs1`/`xs2`) had five columns and **no strand at all**; the WGS asset
  numbered exons in *coordinate* order, so MTOR — minus strand — carried
  `exon_num 0` at its lowest coordinate while its real exon 1 is at its
  highest. Anything deriving E1 from those files got the wrong end of every
  minus-strand gene.

  GENCODE's `exon_number` is transcription-ordered and `MANE_Select` names the
  agreed transcript, so the question is resolved once at build time and written
  into the asset as an explicit `is_e1` column. Canonical-transcript policy is
  `--transcript-overrides` → MANE Select → GENCODE basic protein-coding →
  Ensembl canonical → longest CDS; the build **fails** if the GTF carries no
  MANE tags at all, which is what silently happens with Ensembl's frozen
  GRCh37 release 87.

  New columns are additive — the first five are unchanged and the existing
  parser produces identical genes and coordinates: `transcript_id`,
  `exon_number`, `strand`, `is_e1`, `is_alt_e1`, `is_first_captured`.

  Three panel symbols (`H3F3A`, `HIST1H3B`, `PAK7`) were renamed by HGNC and
  match nothing in a current GTF. They are carried by an explicit alias table
  and asserted, because the failure mode is a gene silently losing its
  annotation rather than an error.

  **"First exon" is not one thing.** Genes carry a median of 13 distinct
  annotated first exons, because alternative promoters are the norm, so a
  single boolean cannot describe what a tile is. Three columns:

  | tile overlaps… | column | xs1 / 128 | xs2 / 146 |
  |---|---|---:|---:|
  | canonical transcript's exon 1 | `is_e1` | 25 | 33 |
  | another basic protein-coding transcript's exon 1 | `is_alt_e1` | +15 | +15 |
  | most 5′ captured tile (always exists) | `is_first_captured` | 128 | 146 |

  MSK-ACCESS tiles coding hotspot exons, so AKT1's canonical exon 1 sits 15 kb
  past the panel's most 5′ tile — but many genes are captured at an
  *alternative* promoter instead, which a MANE-only view misses entirely. 40
  `xs1` genes have a tile on some basic protein-coding first exon; 88 have
  none. `is_first_captured` exists for every gene but is frequently an internal
  exon, which is not a promoter proxy and must not be read as E1.

  Which transcript is canonical is configurable per gene via
  `--transcript-overrides` (a `gene<TAB>transcript_id` TSV), because a panel
  designed around specific clinical transcripts should not have MANE imposed on
  it. A transcript that is absent from the GTF, or belongs to a different gene,
  is a **hard error** — a silent fall back to MANE would produce an asset that
  disagrees with the file the operator wrote.

  This also bounds the existing `filter_fsc_to_e1` defect: of the 25 `xs1`
  genes with a canonical E1 tile, its lowest-start pick is correct for 18 and
  wrong for 7 (6 minus-strand). The larger issue is the 88 with no captured
  first exon at all, for which it emits a row labelled E1 that is an arbitrary
  internal exon.

- **`krewlyzer validate-output`** — checks a finished output directory against
  the contract its consumers rely on. Three layers, in increasing order of what
  a schema alone can catch: every consumed table present and shaped correctly;
  domain invariants (frequencies sum to 1, chromosomes `chr`-prefixed, the six
  FSC channels partition `total`, FSD carries only size-bin columns); and
  **anti-degeneracy** — a metric that is identical across every sample is an
  error, not a pass.

  That last layer is the point. Run against a real 0.8.3 cohort the schema
  passes completely, while `WPS_background.nrl_bp` ≡ 150.0,
  `nrl_deviation_bp` ≡ 40.0, `periodicity_score` ≡ 0.3333 and
  `adjusted_score` ≡ 0.0 in every sample: four of the five columns that table
  contributes carry no information. A schema-only gate certifies that directory
  as good.

  Exit codes are `0` satisfied, `1` contract violation, `2` structural (missing
  directory, unreadable Parquet) so a workflow can retry on 2 and escalate on 1.
  Cross-sample degeneracy below two samples is reported SKIP, never PASS.
  Declaring a column legitimately constant requires a written
  `constant_reason`, so silencing a finding costs a justification.

  `--json-report` emits stable finding ids for trend tracking.
  `scripts/validate_output.py` runs it from a checkout.

- **`krewlyzer validate-cohort`** plus the `KREWLYZER_VALIDATE_SAMPLE` and
  `KREWLYZER_VALIDATE_COHORT` Nextflow modules — the gate split into a scatter
  and a gather so it scales to a real cohort.

  A sample directory is ~1.5 GB (`WPS.parquet` alone is ~120 MB), so re-reading
  tens of thousands of them is not viable. `validate-output --fingerprint-out`
  reduces each sample to a ~20 KB fingerprint — a hash and two counts per
  column — and `validate-cohort` compares those. Reading is projected to the
  declared columns and bounded by `TableRule.scan_rows`, which roughly halves
  per-sample time and, more importantly, makes memory independent of cohort
  size.

  The split is not just an optimisation: degeneracy is inherently cross-sample.
  On a real cohort every sample passes `validate-output` individually while
  `validate-cohort` fails, because no single sample can distinguish "this
  metric is a constant" from "this is its value here".

- **`run-all` now writes `{sample}.validation.json` and
  `{sample}.fingerprint.json`** on Parquet runs, and `--strict-validation`
  makes a contract violation fail the run.

  Emitting is on by default because the fingerprint is a cheap byproduct here —
  the tables are already written — and it is what makes `validate-cohort`
  affordable later; leaving it opt-in would in practice disable the only check
  that catches a constant metric. Failing is opt-in because a contract rule
  that turns out too strict should not take down a cohort. Skipped entirely for
  `tsv`-only runs, since the contract describes the Parquet surface downstream
  reads. A checker that throws is caught and logged: it must never lose a
  completed run.

- **`WPS_background.nrl_at_band_limit`** — marks a right-censored NRL estimate,
  where the spectral peak sat on the edge of the 140-250bp search band so
  `nrl_bp` is that bound rather than a measurement.

  On real plasma this is **21% of Alu groups for XS1 and 43% for XS2**, and
  those groups are indistinguishable from interior ones by `periodicity_score`
  or fragment support — so a consumer reading `nrl_bp = 250.0` had no way to
  tell "the repeat length is 250bp" from "no nucleosomal peak was found". The
  same *present, plausible, wrong* failure mode the NRL fix itself addressed,
  one level down.

  Not triggered by a long period: 400bp and 2000bp synthetic signals both
  resolve to 225-235bp inside the band. Only the *absence* of periodicity pins
  the edge, so the flag means "no peak found", not "period too long".

  Additive and optional, so existing consumers are unaffected; the contract
  gate accepts directories written before it existed.

- **Every feature tool now accepts `--output-format` and `--compress`.** Eight
  of eleven had neither, so `krewlyzer fsc` could only write TSV while
  `run-all --output-format parquet` wrote Parquet -- and Parquet is all the
  downstream consumer reads. Anyone running a single tool got output nothing
  could load, with no error.

  The computation was never the problem: standalone `wps` and `run-all` produce
  byte-identical `WPS_background` on the same input, because both route through
  the same single-pass `run_features()`. Only the CLI layer hardcoded the
  format defaults, and the underlying processors already accepted both
  parameters.

  `scripts/check_output_format.py` could not catch this -- it verifies that
  internal call sites *forward* the parameters, not that the CLI ever lets
  anyone set them. A new test asserts every feature command exposes both.

  The eleven per-tool Nextflow modules now pass `params.output_format` and
  `params.compress_tsv` through as well; previously only `runall` did.

### Changed

- **WPS PON scoring moved from Python to Rust** (`rust/src/wps.rs::apply_pon_zscore`).
  It was the last PON z-score still computed in Python, and it was the largest:
  89k anchors, a ±30 lag search each, about 5.4M correlations.
  `.agents/rules/architecture.md` puts "PON z-score", "loops over >1000 rows"
  and "row-level computation" on the Rust side; this was all three.

  Measured on a real 76,595-anchor output against a shipped PON: **9.5 s
  against ~17 min**, roughly 107×.

  Written in Python first on purpose, and that is not an apology — three of its
  decisions changed under measurement and would not have survived being written
  in the faster language first: the `log1p` amplitude (raw range correlates
  +0.512 with depth), the Fisher transform (bounded *r* left 302 of 400 anchors
  unable to reach +2), and the deliberate absence of a phase-shift baseline
  (intraclass correlation 0.479). The port is **bug-for-bug**, including a tie
  in the lag search resolving to the most negative lag — measured incidence 0
  in 317 anchors, and correcting it would have destroyed the oracle's ability
  to tell a porting slip from an intended change.

  The Python reference is frozen as that oracle in
  `tests/unit/test_rust_python_equivalence.py`. Nothing imports it outside
  tests; the shipping module is now a ~40-line call. Tolerance was fixed at
  `1e-6` relative *before* the first comparison; measured worst case **2.2e-13**
  on synthetic anchors and **9.0e-14** against real data.

  `apply_wps_pon` now takes the PON **path** rather than a loaded model, and
  `baseline_attr` is renamed `baseline_table` — the argument names a table in
  the parquet, not an attribute on an object.

- **Two silent-read traps found while porting**, both of the "present,
  plausible, returns nothing" class that this release is mostly about:

  Every shipped PON stores `table` and `region_id` as Arrow `large_string`,
  never `string`. A reader that downcasts to `StringArray` gets `None` and
  yields an *empty* baseline — a legitimate state that degrades silently
  instead of raising. `pon_model.rs::PonModel::load` does exactly that and is
  blind to every PON this project has ever shipped. It survived because it has
  **no callers**: each reader loads what it needs, and `pub` items are exempt
  from dead-code warnings. Recorded in `architecture.md` rather than deleted,
  pending an explicit decision on scope.

  Vector columns are `list<double>` from the Python builder and `list<float>`
  from the Rust one. The new reader accepts both and logs the type it could not
  read, rather than reporting no anchors.

- **Four `eprintln!("DEBUG: …")` calls in `wps.rs` now go through the logger.**
  They wrote to stderr on every WPS run, below no level and past every filter.

- **The two PON blocks that were built, stored, and read by nothing are now
  applied.** Found by tracing all 21 baseline blocks from build → parquet →
  read → apply; 19 were reaching scoring code and two were not.

  `wps_baseline_panel` (326 anchors in the xs2 model) — `apply_wps_pon` ran
  only on the genome-wide WPS, so `{sample}.WPS.panel.parquet` shipped raw.
  The anchors closest to the targeted regions were the one WPS output with no
  comparison to a healthy cohort. They now carry the same derived and z-scored
  columns as the genome-wide file. The shape statistics borrow the genome-wide
  `wps_shape_baseline`: a few hundred panel anchors is too few to fit a second
  one, and they overlap the genome-wide set.

  `gc_bias_ontarget` (25 bins) — `PonModel.get_mean` and `get_variance` read
  `self.gc_bias` only, so on-target FSC and FSR normalised against the
  genome-wide GC curves. Capture enrichment shifts the GC profile, which is the
  entire reason panel mode fits a second block. `{sample}.FSC.ontarget`
  `*_log2` and `*_reliability` values change as a result. A PON without the
  block falls back to the genome-wide curves rather than dropping the column.

- **A scored column is NaN when its baseline is absent, not 0.0.** Six
  fabrications in the apply path, after `zscore_or_nan` removed nine from the
  baseline classes:

  | where | when | was | now |
  |---|---|---|---|
  | `fsc_processor` | no `gc_bias` | `{ch}_log2 = 0.0` | NaN |
  | `fsc_processor` | no variance | `{ch}_reliability = 1.0` | NaN |
  | `fsr_processor` | no long fragments | `ratio = short_count` | NaN |
  | `fsr_processor` | ratio ≤ 0 | `short_long_log2 = 0.0` | NaN |
  | `region_entropy.rs` | σ unmeasurable | `z = 0.0` | NaN |
  | `region_entropy.rs` | σ column absent | σ ← 1.0, mean ← 0.0 | NaN |

  Zero is never the cautious choice. A log2 ratio or z-score of zero says
  "this sample sits exactly at the healthy baseline" — the most confident
  statement either column can make, asserted precisely when nothing could be
  compared. Measured: with `gc_bias` absent, three windows whose raw values
  differed fourfold all read `0.0`.

  The Rust pair defeated the Python fix until both were done. `entropy_std`
  defaulted to `1.0` and `entropy_mean` to `0.0` — a standard normal — so a
  builder storing NaN for a single-donor label produced the raw difference
  rather than no score. And `position(...).unwrap_or(0)` read *column zero*
  when a column was not found, which in a PON parquet is `table`.

  `region_entropy_processor` was the fifth site of the `sample_std_or_nan`
  defect and the only one outside `pon/build.py`.

- **`scripts/build_pon_unfiltered.sh` → `scripts/build_pon.sh`**, taking assay
  and variant as arguments. The old script was hardcoded to xs2 and carried a
  header claiming "47 samples" inherited from the xs1 copy it was made from —
  while the xs2 model it produced records 21. Four models built from four
  edited copies of one script is how that happens.

  It also passes `--keep-sample-outputs` and `--cohort-label`, and **ends by
  running `validate-pon` on what it built**. A build that produces a model the
  gate rejects has not succeeded, whatever `build-pon`'s exit code said.

  `docs/guides/building-pon.md` gains the rebuild runbook: what to watch in the
  log, why the sample outputs are kept, and the LFS ordering that has to be
  right.

- **`MIN_SAMPLES_PER_KEY`** names the ≥3 floor once in `pon/build.py`. FSC gene
  and FSC region have required it since they were written and WPS acquired it
  in `4cd634b`; the four now agree by construction rather than by three
  separate literals happening to match.

- **OCF PON logging distinguishes "absent from the baseline" from "matched but
  unscoreable".** Both correctly write NaN, but collapsing them reported
  `0/1 regions matched` for a region that matched perfectly well and simply has
  no variance in the cohort. That is the difference between "rebuild the PON"
  and "expected", and only the log can say which.

- **`tests/integration/test_pon.py`'s PON fixture used a schema that has never
  existed** — `version` / `genome` / `sample_count` where real PONs write
  `schema_version` / `assay` / `n_samples`. Since `PonModel.load` reads through
  `meta.get(key, default)`, it loaded as a completely empty model and the tests
  asserted only `is not None`. `test_pon_model_loading` had been marked
  `skip("PON parquet schema requires production format")` — true of the
  fixture, not the loader. Fixture corrected against the bundled PON, test
  unskipped, and both now assert real field values.

- **PON scoring was skipped under `--output-format parquet` in three more
  places.** Same shape as the FSD defect below: callers name a hardcoded
  `.tsv`, the Rust writer honours `--output-format`, and a bare `.exists()` is
  then False.

  - `apply_fsc_gene_pon` returned `None` with "file not found" and added no
    `depth_zscore`
  - `apply_fsc_region_pon` and the e1-only filter, identically
  - `process_region_entropy` skipped the whole step

  All four now resolve with `resolve_table_path`. Measured before and after on
  the bundled PON: `depth_zscore` absent → present with 5/5 populated.

- **TFBS and ATAC emitted `z_score = 0.0` when there was no baseline.** Zero is
  not a neutral placeholder — it is the most confident claim the column can
  make ("this sample sits exactly at the healthy baseline"), asserted on the
  strength of having no baseline at all, and indistinguishable from a measured
  zero. Now `NaN`, with a WARNING naming how many labels are affected. Applies
  both when no `--pon-model` was given and when the PON lacks the table.

### Removed

- **271 lines of dead Rust.** `_core.wps.apply_pon_zscore` (173 lines) plus
  `load_wps_baseline_from_parquet`, `phase_shift`, `PHASE_MAX_LAG` and the
  parquet imports that existed only to serve them. The crate now builds with
  zero warnings.

  `_core.wps.apply_pon_zscore` in detail: It emitted one scalar z
  per anchor from `wps_long_std`/`wps_short_std` — v1.0 baseline field names,
  while every shipped PON is v2.0 vector format — and pushed `0.0` where σ was
  not positive. It was also unreachable: the call was gated on
  `pon._source_path`, an attribute nothing in the codebase sets. Dead,
  schema-obsolete, fabricating, and implementing the statistic measurement
  refuted.

- **`PonModel.save`** — a second serializer that wrote only the metadata block,
  producing a PON with no baselines at all, while `build-pon` used
  `_save_pon_model`. Nothing in production called it. Removed rather than
  completed: a second writer is a second thing to keep in step with every new
  block.

### Fixed

- **`pon_stability` was an unnormalised inverse variance and collapsed to zero.**
  `1 / (mean(σ²) + 0.01)` only ever looked sane because it was fed the wrong σ —
  `get_stats` returned the first size bin's spread for every size. Once each bin
  got its own, the true magnitudes showed: FSD σ is in fragment counts,
  111–4,573 on xs1 and 947–35,961 on xs2, so `mean(σ²)` reached 1.6×10⁶ and
  8.3×10⁷ and the reciprocal wrote `0.000000` at six decimals for **every arm**.
  The `0.01` floor assumed σ ≈ O(1); it never was. Caught by the
  anti-degeneracy check on a real XS2 sample — invariant #1 working.

  Now `1 / (1 + mean(CV²))` with CV = σ/expected, bounded in **(0, 1]**.
  Dividing by `expected` is justified, not convenient: measured on both models,
  `d log σ / d log expected` is **0.83** and **0.95** — close to 1, so the
  spread is between-donor variation rather than Poisson counting noise (which
  would give 0.5), and the ratio is genuinely scale-free.

  On real output: 41 distinct values per assay at six decimals, against 5 and 1
  before. xs1 spans 0.714–0.758, xs2 0.865–0.926 — and that difference is
  interpretable, the 21-donor xs2 cohort agreeing more tightly than the
  47-donor xs1 one. The between-arm spread is only ~6% but it is real rather
  than estimation noise: split-half over odd/even bins gives r = 0.834 and
  0.997, a full-length reliability of **0.91** and **0.999**.

  **Old and new values are not comparable** — the scale changed from an
  unbounded inverse variance to a bounded agreement score.

- **`pon_stability` was declared `vary=BOTH`, which it cannot satisfy.** It is
  computed from the PON's σ alone, with no sample value entering it, so every
  sample scored against one model gets the same 41 numbers. Now `vary=WITHIN`,
  which still requires it to differ down the rows — the check that caught the
  collapse above.

- **The gate could not see four of the six tables Parquet mode dropped.**
  `.OCF.parquet` and all three `.sync` tables were absent from the output
  contract; only the two on/off-target summaries were declared, and they are
  what reported the loss. All four are declared now, with `ocf_z` marked
  `requires_pon` — the `.sync` tables carry the per-position profiles the
  summaries are reduced from, which is the large half of OCF.

- **`FSC.regions.is_e1` / `is_alt_e1` were declared `string` and written
  `int64`.** `gene_bed.py` parses `fields[8] == "1"` into a Python bool, which
  lands as int64 0/1 — so the contract was wrong, not the writer. The
  synthetic cohort wrote strings too, so fixture and contract agreed with each
  other and neither with the code, which is how it survived. These columns are
  new in 0.9.0, so nothing older disagrees.

- **`fsc_gene_ratios_sum_to_one` flagged regions that have no fragments.** All
  six channels are zero, so the sum is zero and the row reads as a maximal
  partition failure — "worst deviation 1.000000" — when nothing is wrong with
  it. 3 of 1725 regions on a real XS1 plasma sample, 13 of 1725 on a shallow
  one, making the count a function of sequencing depth and burying any real
  break among them. Zero-fragment regions are now excluded; a region with even
  one counted fragment must still partition it.

- **`BreakPointMotif` was scored against the `EndMotif` baseline** — and so
  were the two on-target motif tables. `apply_motif_pon` used
  `pon.mds_baseline` for all four, an **end-motif, genome-wide** block.

  An end motif is the 4-mer at the fragment's 5′ terminus, what the nuclease
  left. A breakpoint motif spans the cut site and includes reference bases
  *not present in the fragment*. The two frequency vectors correlate only
  **0.696** on the same sample, so `frequency_z` there measured the offset
  between two definitions rather than any departure from healthy:

  | | `EndMotif` median / >10 | `BreakPointMotif` median / >10 |
  |---|---|---|
  | XS1 | 1.82 / 0 of 256 | 5.85 / **70** of 256 |
  | XS2 | 4.47 / 39 of 256 | 11.25 / **136** of 256 |

  A correctly fitted baseline gives a median near 0.67 — the half-normal
  median. Demonstrated on synthetic cohorts with the real correlation
  structure: median |z| 6.75 with 86 of 256 beyond 10 against the end-motif
  baseline, **0.75 with none beyond 10** against its own.

  The PON gains `breakpoint_motif_baseline` and
  `breakpoint_motif_baseline_ontarget`, built by both routes. `mds_mean` and
  `mds_std` are NaN in those blocks: MDS is defined on end motifs, and a number
  there would be a different statistic under the same name.

  `mds_baseline_ontarget` needed no new work — it already existed and was
  already used for the whole-sample MDS z, just not for the per-motif
  frequencies. A PON without the breakpoint blocks (every one built before
  0.9.0) now yields no `frequency_z` on those tables rather than a wrong one.

- **A σ of 10⁻¹⁷ was used as a divisor.** Every PON built to date carries
  positions whose baseline spread is floating-point residue: 4.6 % of positive
  σ in xs1.all_unique, 12.0 % in xs2.all_unique, 47.2 % and 55.4 % in the
  duplex pair. On a real XS2 plasma sample that produced **728,007**
  `wps_nuc_z` above 100 and **354,260** above 10⁶, peaking at 6.1 × 10¹⁸.

  WPS is (fragments spanning a position) − (fragments ending near it), and each
  fragment carries a fractional GC-correction weight. Where no donor had
  coverage, or the two terms cancel, the true value is zero — but it computes
  as ~10⁻¹⁷ rather than `0.0`, so the exact `min == max` test added earlier in
  this release never fired. `wps_tf` corroborates it: 0 % residue and 185,079
  honest NaN, because TF-sized fragments are rare enough that those positions
  sum to exact zero.

  `SIGMA_FLOOR = 1e-9` now applies in the builder (`element_wise_std`,
  `mean_and_sd`) *and* in the scorers, so the four models already in the wild
  are safe without a rebuild. Not a taste threshold: across the 24.7 M positive
  σ of the shipped xs1.all_unique baseline, 1,177,647 sit below 10⁻¹², **none**
  sit between 10⁻¹² and 10⁻⁶, and the rest are measurements — 10⁻⁹ is the
  log-space midpoint of six empty decades. Mirrored in
  `pon/model.py::SIGMA_FLOOR` and asserted equal in `validate/claims.py`.

  Measured on a real XS1 plasma sample against the **unchanged** shipped PON:
  max |z| falls from 2.8 × 10¹⁷ to 3.7 × 10⁴ and values above 10⁶ from 18,398
  to **zero**.

  `scripts/check_pon_env.py` gains a matching probe. The existing one asserts
  that *identical* donor vectors give NaN and passed throughout, because the
  real case is *near*-identical; the new one was confirmed to fail against the
  pre-fix binary before it passed against the fixed one.

- **`--output-format parquet` silently discarded every OCF table.** All six —
  `OCF`, `OCF.sync`, `OCF.{on,off}target`, `OCF.{on,off}target.sync`. Measured
  on a real XS1 plasma BAM: 44 logical tables under `both`, **38** under
  `parquet`, exactly the OCF six missing.

  The OCF temp directory is an internal intermediate — Python moves the files
  to their final names and converts them, because `_core.ocf.apply_pon_zscore`
  reads TSV line by line. `pipeline.rs` nonetheless dispatched that
  intermediate write on the user's `--output-format`, so Parquet mode wrote
  `all.ocf.parquet` while the mover looked for `all.ocf.tsv`. Nothing matched,
  nothing moved, the temp directory was deleted. No warning, because an absent
  file is indistinguishable from "OCF was not requested".

  The FSC counts three lines above already carried the right rule — *"an
  internal intermediate; keep as TSV"*. OCF follows it now, and the mover
  reports an empty intermediate as an error. The `.sync` tables are the large
  ones (483 KB TSV vs 56 KB Parquet), so this removed orientation-aware
  fragmentation from precisely the format the release ships in (invariant #2).

- **On-target FSD was never PON-scored under Parquet.** The same defect one
  branch below its own fix: `.exists()` on a hardcoded `.FSD.ontarget.tsv`,
  fifteen lines under the comment explaining why the genome-wide branch had
  stopped doing that. Confirmed on real XS1 and XS2 plasma samples — 69 columns
  and zero `_logR` against the genome-wide table's 137. Resolved with
  `resolve_table_path`; an absent table is now warned about.

- **On/off-target OCF left its intermediate `.tsv` beside the Parquet.**
  `apply_ocf_python_pon` wrote the final format but never called
  `cleanup_intermediate_tsv`, which the genome-wide path does — so a Parquet
  run shipped two files for one table with no way to tell which was current.

- **`fsd_only_size_bins` fired on every PON-scored FSD table.** The check's
  reserved column set was written for the raw table and never updated when PON
  scoring began writing into the same file, so it reported all 67 `{bin}_logR`
  columns plus `pon_stability` as stray — 68 spurious errors on every scored
  sample. A gate that fires on correct output is a gate nobody reads. It went
  unnoticed because the synthetic cohort carried no PON columns until now, so
  the check had never once seen the shape it runs against in production.

- **The WPS column reference documented five columns that do not exist, missed
  eight that do, and typed the profiles as scalars.** Found by diffing the
  reference against a real scored table instead of reading it.

  `wps_nuc_smooth`, `wps_tf_smooth`, `wps_nuc_mean`, `wps_tf_mean` and
  `wps_tf_z` were never written. `capture_mask`, `local_depth` and the six
  derived PON columns were. And `wps_nuc`, `wps_tf`, `prot_frac_nuc`,
  `prot_frac_tf` and `wps_nuc_z` are 200-element **lists**, documented as
  `float` — so the three worked examples indexed columns that do not exist and
  raised `KeyError`. All three are rewritten and were run against a real
  76,595-anchor table before being committed.

  A sweep now checks every `df["col"]` reference in every Python block of
  `output-files.md` against real schemas from a full run: 0 of 40 table
  sections reference a column that does not exist.

- **FSD's histogram range was documented as the filter range.** `meaning.py`
  said "5 bp bins over 65–1000 bp"; the histogram is 67 bins over `[65, 400)`.
  Fragments of 400 bp and above are excluded from the bins **and** from
  `total`, so a long-fragment fraction computed against `total` had a
  denominator that silently excluded them. Corrected, with the range pinned in
  `validate/claims.py` so the two cannot drift again (invariant #5).

- **The FSD PON columns were documented nowhere.** `{bin}_logR` and
  `pon_stability` — the entire product of PON scoring for FSD — appear in
  neither `output-files.md` nor `meaning.py`. Both are now described, including
  what `pon_stability` means and why it is NaN rather than 0.990 when no σ
  could be measured.

- **WPS z-scores were written to a file nothing reads, then destroyed their own
  input when that was fixed.** Two defects stacked, both introduced by the Rust
  port earlier in this release and both caught by reviewing the *product*
  rather than the code.

  `run-all` passes `{sample}.WPS` as the output base — a stem carrying a
  compound extension. `Path("s.WPS").with_suffix(".parquet")` reads `.WPS` as
  the suffix and replaces it, so the scored 18-column table landed on
  `{sample}.parquet` while `{sample}.WPS.parquet` stayed the raw 11-column
  profile. Downstream reads Parquet only (invariant #2) — the same failure the
  `--output-format` fix removed earlier in this release, in a second disguise,
  under a comment that asserted the correct behaviour while the code did the
  opposite.

  Fixing the path exposed the second: the normal case *is* in place, and the
  scorer streams its input in batches while `File::create` truncated that same
  file out from under the reader. It now writes a sibling temp and renames
  atomically, so a crash leaves the original intact rather than a half-written
  product, and a return of 0 still writes nothing.

  Every earlier test used a simple stem (`tmp_path / "o"`), which has no
  compound extension and so could not see either. The new tests use the shape
  the caller actually passes.

- **The four shipped PONs are stamped `0.9.0`.** They were built from
  `develop`, where the version still read `0.8.3`, so every model recorded the
  previous release however new the code was. `krewlyzer_version` now means the
  release a model is *published* with — which is what the compatibility guard
  needs — while `build_date` still records when it was built. Only the metadata
  row changed: all four cohort digests, block counts and row counts are
  unchanged, and `validate-pon` passes on the stamped files, which are the
  files that ship.

- **`validate-pon` reported `0 sample(s)` after checking four models.** The
  summary line is shared with `validate-output`, which counts samples; the PON
  gate fills no samples, so it printed a line saying nothing was inspected
  directly above one saying the contract was satisfied. It now reports what it
  actually checked: `4 model(s)`.

- **Every FSD log-ratio was scored against the wrong size bin.** The largest
  output defect found in this release, and it reached every sample ever
  normalised against a PON.

  `size_bin` is an integer in every sense that matters, and it is stored as a
  **double**: a PON is one long-format table, so every row belonging to another
  block carries a null there and the union column comes out `float64`. The
  reader called `row.get_int()`, which *errors* on a Double rather than
  coercing, and the error fell through to `unwrap_or(0)`.

  So every `size_bin` became 0. An arm's `size_bins` was 67 zeros,
  `size >= *size_bins.last()` held for every size, and `get_expected` returned
  the **last row's** expectation for all 67 bins.

  Measured on a shipped PON and a real sample: **41/41 arms** matched the
  last-bin baseline exactly and the bin-matched baseline not at all. After the
  fix, 41/41 match bin-matched and 0/41 match the old behaviour. The correction
  is large — median log2 shift −1.05, maximum |Δ| 5.10.

  Nothing could have caught it downstream. The log-ratios still varied across
  bins, because the sample numerator varies, so they were present, finite,
  non-degenerate and wrong — invariant #1's failure mode one level subtler than
  the constant it was written for.

  **The PONs are not affected and do not need rebuilding**; the reader was
  broken, not the model. Samples normalised against a PON do need re-running.

- **`pon_stability` used one size bin's sigma for the whole arm.**
  `FsdBaseline::get_stats` returned `std.first()` regardless of the size asked
  for. Measured on the shipped xs1 all-unique PON: sigma varies **41.6×**
  (median) across an arm's 67 bins, up to 56.4×, so `pon_stability` was wrong
  by a median of **4709%** on all 41 arms. Sigma is now interpolated at the
  requested size, exactly as `expected` already was.

- **The same column-lookup defect closed in `ocf.rs`, the third and last copy.**
  `position(...).unwrap_or(0)` made an absent column read column zero, and
  `ocf_mean`/`ocf_std` defaulted to `0.0`/`1.0` — together making z the raw
  difference from zero. OCF's values parse correctly today (verified against a
  shipped PON: an observation 2σ above the mean scores exactly 2.0), so this
  closes a landmine rather than fixing a wrong number. It would have fired the
  moment a column was renamed. The `table` lookups in `fsd.rs` and
  `region_entropy.rs` are by name now too.

  Two `unwrap_or(0)` lookups remain, both on **TSV headers** rather than PON
  columns, where column zero genuinely is the label in most files. Left alone
  deliberately.

- **Three more fabricated defaults on the FSD baseline path**, the same family
  removed from nine baseline classes as `zscore_or_nan` this release: an
  unreadable sigma defaulted to `1.0` (which with the 0.01 floor reads as a
  `pon_stability` of 0.990, indistinguishable from a measurement), an
  unreadable expectation to `0.0`, and `position(...).unwrap_or(0)` made a
  column that could not be found read **column zero** — `table` — the same
  defect already removed from `region_entropy.rs` and missed here. Rows with an
  unreadable `size_bin` or `arm` are now skipped and counted in a warning
  rather than silently collapsing onto bin 0 or an empty key.


- **WPS z-scores were written to a file nobody reads.** `apply_wps_pon`
  honoured `--output-format`, whose default is `tsv`, while the Rust step
  writes `.WPS.parquet` unconditionally. A default run therefore produced two
  files: a `.WPS.tsv` carrying all seven PON columns and a `.WPS.parquet`
  carrying none. Downstream reads Parquet only (invariant #2), so WPS scoring
  was present on disk and absent from the product.

  Measured on a real 89,034-anchor run: the TSV had 18 columns at 928 MB, the
  parquet 11 at 144 MB, and the parquet was the older file. WPS is Parquet-only
  by contract precisely because of that size ratio — 200-element vectors are
  ~6× larger as text.

  The writer no longer takes an `output_format` at all, so the knob cannot be
  set wrong; when a run requests another format, the WPS exception is logged
  rather than silently applied. Introduced in `8265ad3`, and missed because
  every unit test passed `output_format="parquet"` explicitly.

- **FSD log-ratios accumulated on every re-run.** `apply_pon_logratio` found its
  size bins by taking any header whose text before the first `-` parsed as an
  integer — so `65-69_logR`, a column it had written itself, came back as bin 65
  on the next pass. Each run then appended a fresh set of log-ratios *and*
  log-ratios of the previous ones.

  Measured on a real 67-bin sample: **69 columns raw, 137 after one pass, 273
  after two**, every `_logR` name repeated. `_write_fsd_output` reads that back
  with pandas, which renames the collisions to `_logR.1` / `_logR.2` and writes
  those to disk. The correct answer was in the file three times with no way to
  say which was current — and `read_csv` returns the first, which is the oldest.

  Nothing marked the work as done, so a rerun into the same directory, a
  Nextflow retry or a resumed job all triggered it. The normaliser now drops the
  columns it previously produced and rebuilds them, so running it twice gives
  byte-identical output; a size bin is recognised as exactly `{int}-{int}`; and
  it logs when it is replacing rather than appending.

  **The PONs are unaffected** — verified, not assumed. Their cohorts were built
  with `--skip-pon`, so no `_logR` column ever existed for the builder to
  mistake for a bin, and all four models carry exactly 41 arms × 67 bins with no
  duplicates.

- **Two more fabrications in the same function.** `log_ratio = 0.0` when the arm
  is absent from the baseline, and `pon_stability = 1.0` when no σ was measured.
  Zero says "exactly at the healthy baseline" and 1.0 is what an average
  variance of 0.99 would give — both specific readings asserted where nothing
  was measured. Now NaN, as in `zscore_or_nan`, the FSC log2, the FSR ratio and
  the entropy z.

- **The vector σ had the same residue defect, in a different function.** The
  previous fix went to `mean_and_sd`, which serves the *scalar* shape
  statistics. `wps_baseline`'s 200-element `wps_nuc_std` comes from
  `element_wise_std`, a separate implementation carrying its own `sd > 0.0`
  guard — so the fix left every vector σ untouched, and a re-aggregated cohort
  came back byte-identical.

  This is the one that matters. Measured in the shipped models: residue σ
  reaches 4.5% of usable positions in `xs1.all_unique`, 11.8% in
  `xs2.all_unique`, 47.2% in `xs1.duplex` and 55.4% in `xs2.duplex`, touching
  38–74% of anchors. A typical real σ there is 0.4–1.2, so a one-unit deviation
  scores z ≈ 10¹¹.

- **The Rust `mean_and_sd` reported floating-point residue as a spread.**
  `if sd > 0.0 { sd } else { NAN }` is the same hole `sample_std_or_nan` closed
  on the Python side, and it misses the case it exists for: summation error
  grows with n, so identical donors give residue rather than a clean zero.
  21 copies of `0.1` — the xs2 cohort size — yield `7.6e-9`; 8 copies of
  `-0.3333333` yield `3.2e-8`. Both pass `> 0.0` and become divisors. The
  existing test used `[3.0, 3.0, 3.0]`, which cancels exactly, so it passed
  throughout.

  Measured in the freshly rebuilt models, where these reach `compute_z_vector`
  through the same `std > 0` guard:

  | model | positions affected | anchors touched |
  |---|---:|---:|
  | `xs1.all_unique` | 4.5% | 38% |
  | `xs2.all_unique` | 12.2% | 57% |
  | `xs2.duplex` | 55.4% | 74% |

  A typical real σ there is 0.4–1.2, so a one-unit deviation against a residue
  σ scores **z ≈ 10¹¹**. Those are positions where every donor looked the same,
  which is exactly where a sample doing something unusual should have been
  reported as absent rather than astronomically significant.

  Identity is now tested on the values (`min == max`), which is exact and
  invents no tolerance — values one ULP apart keep their spread, pinned by a
  test.

  Found by inspecting `wps_baseline`, the block that is 99% of the file and the
  one `validate-pon` cannot check, because its σ lives inside 200-element
  vectors rather than a column.

- **`build-pon` ran region-MDS at a different fragment cap than `run-all`.**
  It hardcoded `max_len=400`; `run-all` uses 1000, and `run-all` is how every
  sample is measured at scoring time. MDS is normalised entropy, so the wider
  window sees more fragments and reads higher — a baseline fitted over
  65–400 bp and a sample measured over 65–1000 bp are not the same quantity.

  Measured on the xs2 duplex cohort, the same 21 donors aggregated both ways:
  all 146 genes shifted up by 0.0043 ± 0.0016. Against the baseline's own σ of
  0.0043 that is a **median z bias of +1.15** — 86 genes past one σ and 11 past
  two — in every healthy sample, from the cap alone.

  Both call sites now use `sample_params.maxlen`, which defaults to the same
  1000. Invariant #6, caught by diffing a rebuilt PON against its predecessor
  rather than by any test, because nothing crashed.

  The four models rebuilt via `--from-outputs` are unaffected: they aggregate
  `run-all` output, so they already carry the 1000 bp measurement.

- **A kept `build-pon` cache could not be re-aggregated.** `--keep-sample-outputs`
  exists so a rebuild does not re-read every BAM — 55–97 minutes per sample,
  ~15 hours for 47 — and every defect found in the 0.9.0 models has been in
  *aggregation*, so re-checking one should cost minutes.

  It could not, because `process_sample` never called `write_motif_outputs`:
  `run-all` did it at its own call site and `build-pon` did not. A kept cache
  therefore had no `EndMotif` or `MDS` table, even though the same k-mer counts
  reached the model through memory. That is the one input `--from-outputs`
  cannot reconstruct, and `krewlyzer motif` needs a BAM, so it could not be
  backfilled either. Measured against the real 0.9.0 cluster cache: all 47 xs1
  duplex directories were refused, each with `missing .EndMotif`.

  `process_sample` now takes `write_motif_files`, which `build-pon` passes.
  It defaults to `False` so `run-all` keeps writing them itself and nothing is
  written twice. The call has to live there because `write_motif_outputs` takes
  an `ExtractionResult`, which is live inside `process_sample` and never
  returned.

  The resume story is deliberately *"re-aggregate the cache"* rather than
  *"skip finished samples in the extraction loop"*. The in-process path
  collects from live `SampleOutputs` objects, not from the directory, so
  skipping extraction would skip collection too and drop the sample from every
  baseline without saying so. On success the build now prints the exact
  `--from-outputs` command instead of an unactionable "reuse them".

- **`--from-outputs` required extraction assets it never reads.** No BAM, no
  reference, no bin file — but `build-pon` refused when the bundled bin file
  was missing, before reaching the branch that would not have opened it. The
  bin file is LFS-backed, so every `--from-outputs` build failed in CI while
  passing locally.

- **Two Rust baseline readers parse plain TSV and were being handed parquet.**
  `compute_fsd_baseline` and `compute_region_mds_baseline` read with
  `BufReader::lines()` — no gzip, no parquet. `File::open` succeeds on both
  anyway, the header parse then finds no usable columns, and every sample is
  skipped: three samples in, zero out.

  Not an edge case. A `run-all` directory writes `.parquet` and `.tsv.gz` and
  *no* plain `.tsv`, so it is the normal case for the layout `--from-outputs`
  reads. Found against the real 0.8.3 corpus, where `region_mds` came back
  empty from the same files `region_mds_exon` read fine.

  The two failed differently and the quieter one was worse. FSD raised, but
  blamed the backend — "no data returned from Rust", the same misleading
  wording already fixed once in `_compute_wps_baseline`. `region_mds` logged
  one warning and returned `None`, so the block was simply *absent* from the
  model; `validate-pon` iterates the blocks present in the file and skips empty
  ones, so a block that vanished entirely cannot be checked. Build, gate and
  downstream all reported success.

  Inputs are now normalised to plain TSV where the constraint lives, in the two
  callers that know about it. Unreadable inputs are reported rather than
  dropped. Both empty-result paths raise and name an input file.

- **`region_mds` fell back to a standard normal.** `data.get("mds_mean", 0.0),
  data.get("mds_std", 1.0)` makes z equal the raw MDS — about 0.95, an
  ordinary-looking number for a statistic that was never computed. Third
  instance after `_compute_mds_baseline` and `get_periodicity_stats`.

- **A zero spread was reported as a measurement in three of the four PON
  builders.** `pandas.std(ddof=1)` returns `0.0` for identical values, not NaN
  — NaN only when `count < 2`. Only `_compute_fsc_gene_baseline` converted
  that; the other three did not, while carrying comments claiming they did
  ("NaN where pandas could not measure a spread", "an unmeasurable spread
  yields NaN"). A comment asserting behaviour the code lacks is worse than no
  comment: it stops the next reader checking. The Rust twin `mean_and_sd` was
  correct, which is why the WPS blocks passed `validate-pon` and the Python
  ones did not.

  One `sample_std_or_nan` helper now serves all six sites. Identity is tested
  on the values rather than the result: `std([0.95, 0.95, 0.95])` is
  `1.36e-16`, not `0.0` — cancellation in the variance sum leaves residue, so
  a `sd <= 0` guard misses the exact case it exists for, and a z divided by
  `1.36e-16` is `1e16`, worse than the zero it replaced.

- **The PON averaged the edge of the NRL search band in with real
  measurements.** `nrl_bp = 250` is the top of the FFT window, and
  `nrl_at_band_limit` says so on every affected row — the builder ignored the
  flag. Across the xs2 duplex cohort all 174 band-limited rows carry exactly
  250.0, one unique value with zero variance, against 194.9 ± 24.0 for the
  other 414. Twelve of 28 groups are partly limited, four entirely, so those
  groups reported the edge of the search as the healthy expectation.

  The NRL is now fitted from the rows that measured one, and the group keeps
  its row either way — absent, not dropped, because a group xs1 can measure
  and xs2 cannot is information when the two models are compared. New
  `n_at_band_limit` and `n_nrl_fitted` columns record why a baseline is
  missing. Below `MIN_SAMPLES_PER_KEY` measured rows the mean goes too, not
  just the spread: a cohort baseline averaged over one donor is the same
  fabrication as a hardcoded one.

  Periodicity is deliberately still fitted from *all* rows. Those same 174
  band-limited rows hold 174 distinct periodicity values spanning 0.37–0.86 —
  only the peak's position hit the edge, its strength was measured. `nrl_bp`,
  `periodicity_score` and now `nrl_at_band_limit` are all required.

- **`WpsBackgroundBaseline.get_periodicity_stats` invented a standard normal.**
  `row.get("periodicity_mean", 0), row.get("periodicity_std", 1)` made a
  missing column produce a z equal to the raw periodicity — about 0.47, an
  unremarkable number nobody would have questioned. The same fabricated
  baseline the block itself was rebuilt to remove, one level down in the
  reader. Now indexed, so a missing column raises.

  Verified against all three models already built on the cluster by rebuilding
  only the affected blocks from cached per-sample outputs — no BAM re-read.
  `xs1.duplex` went from three `PON.NONPOSITIVE_SIGMA` findings to none;
  `xs2.duplex` and `xs2.all_unique` from one each to none. All three now exit
  0 under `validate-pon`.

- **A `region-mds` failure during a PON build was swallowed by `except: pass`.**
  `region_mds` and `region_mds_exon` are both built by globbing the files that
  step writes, so a failure means two baselines silently missing from the
  model — and the build reported success. Found while inspecting a live
  rebuild: 4 of 4 completed samples had no `MDS.gene.tsv`, and `grep -i mds`
  over 1,803 log lines returned nothing, because there was nothing to find.

  Now warns with the exception type and message, and separately says when the
  gate did not open at all — no gene BED resolved, or the input is a fragment
  BED rather than a BAM. At aggregation, a BAM cohort that produced no MDS
  files at all is an error rather than an empty block.

- **`scripts/build_pon.sh` refuses to run on a pre-0.9.0 krewlyzer.** A 0.8.x
  `build-pon` rebuilds every defect this release fixes, exits 0, and produces
  logs that look clean — the failure is invisible until someone opens the
  model. Caught in practice: the first 0.9.0 rebuild attempt ran 18 minutes on
  `v0.8.3` before the banner was noticed.

  Also corrects the sample-list default from `{assay}_all_unique_pon.txt` to
  `{assay}_allUniq_pon.txt`, which is what the lists are actually called — the
  script had invented a convention rather than using the existing one.

- **`nrl_z` and `periodicity_z` never reached a single output file** — and the
  machinery was fully plumbed. `compute_nrl_zscore` defaulted to
  `group_id="all"`, and no PON has ever held a group by that name: they are
  `Global_All`, `Chr1_All` … `Family_AluY`. Every lookup missed, the function
  returned `None`, and `None` was indistinguishable from "this PON has no
  baseline". The default is now a named `GENOME_WIDE_GROUP` constant, defined
  once, and a group that matches nothing logs what it did find.

  Two defects had to stack for the column to be absent: the fabricated
  `wps_background` baseline (`4cd634b`) *and* this. With the old PON the value
  is `−3.4` for every sample, which is what the fabricated `167.0 / 5.0` gives
  for an `nrl_bp` pinned at 150.

- **27 of 28 NRL baselines were built and never used.** Only `Global_All` was
  scored, though the output carries an `nrl_bp` per chromosome and per Alu
  family and the baseline has one for each. All 28 groups are now scored;
  per-chromosome NRL drift is the reason those baselines exist.

- **An unmeasurable spread produced `z = 0.0`, in twelve places.** Ten baseline
  classes in `pon/model.py` independently ended with
  `if std > 0: return (x - mean) / std` followed by `return 0.0` — nine copies
  of the same three lines, and the same defect nine times. Zero is not a
  cautious answer: it is the most confident claim the column can make ("sits
  exactly at the healthy baseline"), asserted precisely when the baseline
  measured no spread, and indistinguishable from a genuine zero.

  Replaced by one `zscore_or_nan` helper, so it can only be wrong once. Also:
  `FsdBaseline.get_expected`/`get_std` returned `0.0` for an unknown arm (a
  caller dividing by that gets infinity, not an absence), and
  `compute_shape_score` returned `0.0` for an undefined correlation, which is
  a real claim about shape agreement.

- **`WpsBaseline.compute_z_vector` substituted `1.0` for an unusable σ.** Since
  `4cd634b` the builder writes NaN where it could not measure spread;
  `np.where(std > 0, std, 1.0)` is False for NaN, so every one of those became
  a *finite* z — undoing the builder's honesty at the read side, which is the
  harder place to notice. This is the function WPS z-scoring will use.

- **Reading back a file just written could return an older run's data.**
  `read_table` is parquet-first: given `x.tsv` it prefers `x.parquet`. That is
  right when asking "what was produced for this output" and wrong immediately
  after writing a specific file. The Rust backends write plain TSV and Python
  reads it back to honour `--output-format`, so a `.parquet` sibling left by an
  earlier run into the same directory won — which is what a Nextflow retry or
  `-resume` produces.

  Reproduced end to end for region entropy: with a stale parquet present, the
  output carried the **previous run's** `z_score` and `entropy` rather than
  this run's. Fixed at every read-after-write site — region entropy, mFSD, UXM,
  region-MDS gene and exon, on-target MDS — via a new
  `read_exact_table` helper.

  Also reverts an over-correction from earlier in this branch: the post-Rust
  existence check in `process_region_entropy` must be exact, not resolving, or
  a stale sibling satisfies it and the degradation branch never fires.

- **A whole-genome run lost an entire verdict axis.** A panel run splits OCF
  into on- and off-target; a WGS run writes neither and emits a plain
  `.OCF.parquet`. `verdict.py`, `plots.py` and the report's run-facts strip all
  read only the panel pair, so every WGS sample reported OCF absent with the
  file sitting in the directory. Losing an axis makes the verdict read
  *stronger*, not weaker — it shrinks the denominator — which is the dangerous
  direction. The preference order now lives once, in `contract.py`, and all
  three read it.

- **Six optional outputs rendered with no interpretation.** `mFSD`, `UXM`,
  `OCF`, `FSC.regions.e1only`, `fsc_counts` and `correction_factors` got a
  section with a measured shape and nothing else — no lede, no direction, no
  why/how/what — because `test_meaning_registry.py` keyed on `CONTRACT` alone
  and those six are `NOT_CONSUMED`. mFSD in particular had a chart with no
  explanation beside it. The registry now covers everything either command can
  render.

- **Numeric identifier columns were not redacted.** `describe-output` prefers a
  min…max range over the example value whenever one exists, so an integer
  patient key or accession was printed in full by the branch meant to hide it —
  a range over one distinct value *is* the value.

- **`describe-output` and `report` disagreed about the same fact.** The report
  says *gated* / *inventory*; `describe-output` still said *read downstream*,
  a claim about another repository that nothing here keeps in sync. Aligned on
  the report's wording, with the distinction spelled out in the output.

- **README linked to six pages that do not exist.** `/introduction/`,
  `/installation/`, `/usage/`, `/features/extract/`, `/pipeline/` and
  `/citation/` all 404 — they point at a docs layout reorganised out of
  existence. Absolute URLs, so neither mkdocs nor the internal link checker
  ever resolved them.

- **`tests/unit/test_cli_documented.py` checked 8 of 19 commands.** Its regex
  matched only `app.command(name="x")` and silently skipped the eleven
  registered as bare `app.command()(fn)`. It is now cross-checked against typer
  itself, which immediately surfaced a fifth undocumented command, `validate`.

- **The Nextflow pipeline discarded its own validation artifacts, and never ran
  the cohort check.** Three compounding gaps, so the scatter/gather validation
  added earlier was inert end to end:

  1. `run-all` writes `{sample}.validation.json` and `{sample}.fingerprint.json`
     on Parquet runs, but the `runall` module declared neither as an output —
     both were produced and left to die in the work directory.
  2. `KREWLYZER_VALIDATE_COHORT` existed as a module and was **included by
     nothing and called by nothing**. The gather half of the check had no
     inputs and never ran.
  3. `--strict-validation` was not exposed as a pipeline parameter at all.

  The workflow now collects the fingerprints and runs the cohort step, and
  emits `cohort_report`. Tool-level mode (`--use_runall false`) produces no
  fingerprints, so the cohort step is skipped rather than run on a partial set,
  which would report degeneracy that is an artefact of the missing samples.

  **`output_format` now defaults to `parquet` (was `tsv`).** kreview reads
  Parquet only, and a tsv-only run additionally skips per-sample validation
  because the contract describes the Parquet surface — so the old default
  produced a cohort that was both invisible downstream and unchecked, silently,
  since every reader there swallows exceptions and yields an empty feature
  dict. The pipeline warns at start whenever the selection still excludes
  Parquet.

  **Breaking for anyone relying on the pipeline emitting TSV by default**; pass
  `--output_format tsv` or `both` to restore it.

  Three parameters were also read by modules but **declared nowhere**:
  `validate_min_samples`, `silent` and `assay`. Nextflow returns `null` for an
  undeclared parameter rather than failing, so the `?: default` swallowed it —
  the parameters were invisible to `--help` and the docs, and would become hard
  errors the moment `nextflow.enable.strict` is enabled. All three are now
  declared and documented, and a test cross-checks every `params.*` read in a
  `.nf` file against the config.

  `docs/nextflow/outputs.md` gains the validation artifacts and a table of the
  six output families whose values change in 0.9.0; `parameters.md` gains
  `--strict_validation`, `--validate_min_samples`, `--gc_correct`,
  `--queue_size` and the Parquet caveat.

- **`FSC.regions.e1only` selected by coordinate, and emitted a row for every
  gene whether or not it had one.** `filter_fsc_to_e1` sorted by `start` and
  took the first row per gene. It had no strand to work with — the temp BED
  handed to the Rust aggregator was five columns, so the asset's strand and E1
  flags were discarded at that boundary regardless of what the asset contained.

  On a real xs2 sample, **24 of 146 rows were the canonical exon 1**; the rest
  were internal exons labelled E1.

  `FSC.regions` now carries `strand`, `is_e1` and `is_alt_e1` end to end
  (Python `Region` → 8-column temp BED → Rust `GeneRegion` → output), and
  selection is on the flags: a region qualifies if it overlaps the canonical
  transcript's exon 1 **or** another basic protein-coding transcript's first
  exon. Both are real transcription starts, and requiring the canonical one
  discards most of a panel — 25 of 128 xs1 genes against 40.

  **Genes with neither flag are now omitted rather than back-filled.** The
  table drops from 146 rows to 48 on that sample, and every remaining row is
  on an annotated first exon.

  A legacy or custom gene BED still works: the flags are absent, and selection
  falls back to lowest-start with a warning that it is not strand-aware. `.`
  rather than `0` marks an unknown flag, so "the source could not say" stays
  distinguishable from "no".

  **Output-contract impact.** `FSC.regions` gains three columns;
  `FSC.regions.e1only` changes row count and membership. Neither is read by
  kreview today (`e1only` is in `NOT_CONSUMED`), so nothing downstream breaks,
  but any local analysis keyed on the old 146-row shape will.

- **`MDS.gene` row order was non-deterministic.** The writer iterated a
  `HashMap`, and Rust randomises hash iteration per process, so two runs on
  identical input produced byte-different files. A comment above the loop
  claimed "stable, reproducible output ordering" — it sorted regions *within* a
  gene, not the genes themselves. `fsc.rs` already sorted its genes; this did
  not. Verified on a real sample: identical SHA-256 across two runs after the
  fix.

- **`region-mds` E1 was never strand-aware on panel data, and the new assets
  would have silently disabled it for WGS too.** Two compounding problems.

  The strand fix in `identify_e1_regions()` reads `RegionInfo.strand`, but
  `parse_gene_bed()` hard-coded `'+'` for the panel format — the 5-column panel
  BEDs have no strand column to read. So `mds_e1` reported the **last** exon
  for every minus-strand `xs1`/`xs2` gene, which the docs claimed was fixed.

  Worse, format detection keys on **column count** (5 → panel, 8 → WGS,
  anything else → warn and treat as panel). Regenerating the assets took them
  to 11 columns, so the WGS BED would have fallen into the panel branch and
  lost its strand as well — turning a panel-only defect into a universal one.
  The existing E1 tests build `RegionInfo` by hand and never call
  `parse_gene_bed`, so none of them would have failed.

  `region-mds` now recognises the annotated format, reads strand from it, and
  consumes the precomputed `is_e1` instead of re-deriving it — the build-time
  flag comes from a GENCODE `exon_number` and is simply better than the
  coordinate heuristic. Legacy formats still parse; the 5-column one now logs
  a warning that E1 will not be strand-aware rather than quietly producing a
  plausible number.

  `mds_e1` now distinguishes three states instead of two: a value, `0.0` for
  "E1 exists but had no fragments", and **`NaN` for "this gene has no E1 at
  all"**. The last previously collapsed into `0.0` — the worst available
  choice, since MDS lives in `[0, 1]` and lower means more abnormal, so a
  fabricated `0.0` read as maximal tumour signal. It affects 88 of 128 `xs1`
  genes, and every gene when a strandless legacy BED is supplied.

  A legacy 5-column gene BED still parses and still produces per-exon MDS, but
  `region-mds` now **refuses to derive E1 from it** — without strand the
  heuristic returns the last exon for every minus-strand gene. `mds_e1` is
  `NaN` for that input, with a warning naming the fix.

  **Output-contract impact.** `MDS.gene.mds_e1` and `mds_e1_z` change for every
  minus-strand gene on panel data, and for panel genes whose canonical exon 1
  is not the most 5' captured region. Not comparable across the 0.9.0 boundary.

- **`region-mds.md` documented the wrong MDS scale, and contradicted itself.**
  The Formulas section showed an unnormalised Shannon entropy and a "~6.0 to
  ~8.0" range — raw bits, which the tool has never emitted — while the clinical
  table further down the same page quoted ~0.95–1.0. `motif_utils.rs` divides by
  `log2(256) = 8`, so MDS has always been in `[0, 1]`.

  Anyone who built a threshold from the formula section is out by a factor of 8.
  The divisor is now pinned in `validate/claims.py`, so the doc and the code
  cannot drift apart again silently.

- **Fragment coordinates were wrong whenever R1 was the rightmost mate.** The
  BED writer computed `pos() + |tlen|`, correct only when R1 is leftmost. For
  the other orientation the interval was shifted right by roughly
  `tlen - read_length` — measured at 105bp on a real read.

  > **Output change:** `{sample}.bed.gz` moves for every affected fragment, and
  > with it every positional feature — OCF end phasing, WPS fragment centres,
  > TFBS/ATAC and gene/exon overlap, and the GC value in BED column 4. Fragment
  > *lengths* are unchanged, so FSD/FSR/FSC size distributions are unaffected.
  > **Values from before this fix are not comparable**; PON baselines built on
  > uncollapsed input should be rebuilt.

  Measured incidence: **~48% of R1 reads on an uncollapsed BAM**, versus 0.4%
  after collapsing, 0.8% simplex and 0.0% duplex. Consensus callers normalise
  R1 to forward — Marianas (XS1) and fgbio (XS2) both — which is why this
  survived: the primary MSK-ACCESS path barely triggers it, while WGS and
  uncollapsed input run at the full rate.

  The pre-Rust implementation was strand-aware; the 2025-12 rewrite dropped the
  reverse branch while writing a correct sign-aware version forty lines below,
  in the same function. No commit message, doc, comment or test ever mentioned
  it. The same pattern was later copied into `region_mds.rs`, fixed here too.

  Branches on the TLEN sign rather than `is_reverse()`: htslib gives the
  rightmost segment a negative TLEN, and real data contains records flagged
  forward whose mate lies to their left, where the two disagree.

- **The fragment BED could be emitted unsorted**, which makes tabix indexing
  fail and takes every downstream feature with it. A consequence of the fix
  above: a fragment whose R1 is rightmost begins before the read that produced
  it, so read order stopped being coordinate order. The writer now sorts each
  chromosome before writing. Caught by the invariant suite, not by review.

- **Gene- and region-level FSC used different size bands than the genome-level
  table, so identically-named columns meant different things.** The genome-bin
  counter split at `<=100 / <=149 / <=220 / <=260 / <=400` with a sixth
  `ultra_long` channel. The gene/region aggregator split at
  `<100 / <150 / <260 / <400` with no sixth channel. `mono_nucl` therefore meant
  150–220 bp in `FSC.parquet` and 150–259 bp in `FSC.gene.parquet`; a column
  labelled `di_nucl` held the genome table's `long` range; and gene `long` held
  what the genome table called `ultra_long`. A consumer reading both tables into
  one feature matrix was combining channels that do not describe the same thing.

  The bands were never a deliberate gene-level choice. Three places already
  documented the *correct* (genome) bands for these tables: the column table in
  `docs/features/core/fsc.md`, the column table in
  `docs/reference/output-files.md`, and a line in the latter describing
  "146 genes × 6 channels" against an implementation that emitted five. Only the
  code disagreed, so this is a correction, not a redefinition.

  Both paths now call a single `SizeChannel::of`, and the bounds exist in
  exactly one place. Duplicating them is what allowed the drift, so the fix is
  the deduplication rather than a second edit to the same numbers. Gene and
  region tables gain `ultra_long` and `ultra_long_ratio`.

  A fragment that passes the length filter but matches no channel is now
  counted and reported once at write time. It is *not* logged where it is
  detected: that point is inside the rayon loop, and routing a per-fragment
  warning through pyo3-log into Python deadlocks under the GIL — observed while
  testing this change, where it hung the run outright rather than reporting
  anything.

  **Output-contract impact.** `FSC.gene.*` and `FSC.regions.*` change value for
  every fragment in a moved band, and gain two columns. The six ratios sum to 1;
  the five that existed before sum to `1 - ultra_long_ratio`, and the contract
  gate now asserts both so a downstream renormalisation cannot quietly use the
  wrong base. Values from before this fix are not comparable. `FSC.parquet` and
  `FSC.ontarget.parquet` are unchanged — the genome path was always correct.

- **`--generate-json` silently dropped most features for compressed and Parquet
  runs.** Every probe in `FeatureSerializer.from_outputs()` was
  `Path(f"{sample}.FOO.tsv").exists()`, and that gate ran *before* `read_table()`
  (which does understand `.tsv.gz` / `.parquet`). Reconstructing a real
  MSK-ACCESS xs2 output directory (written with both `--output-format both` and
  `--compress`, so every table exists as `.parquet` **and** `.tsv.gz`, but never
  as bare `.tsv`) shows the payload going from **5 to 16 feature families**:

  | | features captured |
  |---|---|
  | before | `mfsd`, `ocf`, `wps`, `wps_background`, `wps_panel` |
  | after | the above plus `fsd`, `fsr`, `fsc`, `fsc_gene`, `fsc_region`, `fsc_counts`, `motif`, `tfbs`, `atac`, `gc_factors`, `region_mds` |

  The three WPS entries survived only because they are probed as `.parquet`;
  `mfsd` and `ocf` survived only because a separate cleanup defect leaves stray
  uncompressed `.tsv` copies of those two outputs behind. Every fragmentomics
  feature — the entire size, motif and regulatory signal — was absent from the
  ML payload.

  > **Note:** this means tidying up those stray `.tsv` leftovers *without* this
  > fix would have made `features.json` strictly worse.

- **E1-only FSC was never generated for compressed or Parquet runs, and was
  misnamed when it was.** Two compounding bugs: `unified_processor` hard-coded
  `outputs.fsc_region = ...FSC.regions.tsv`, so the `outputs.fsc_region.exists()`
  guard was False whenever the real file was `.tsv.gz` / `.parquet` and E1
  generation was skipped entirely; and `filter_fsc_to_e1()` derived its output
  name via `Path.stem`, which strips only the last dot-segment, so a
  `.tsv.gz` input produced `S1.FSC.regions.tsv.e1only.tsv.gz` instead of
  `S1.FSC.regions.e1only.tsv.gz`. Added `strip_table_extension()` for compound
  suffixes.

- **EndMotif1mer was unreadable whenever `--compress` was used.**
  `write_end_motif_1mer()` gzipped the table via `write_table()` and then
  appended the `# c_fraction` / `# entropy` / `# c_bias` / `# sample` footer
  with a plain `open(path, "a")`. The result is a valid gzip member followed by
  raw bytes, which `gzip.decompress()` and pandas both reject with
  `BadGzipFile: Not a gzipped file (b'# ')` — so the **entire table** was lost,
  not merely polluted with footer rows. Every run using `--compress` (i.e. any
  pipeline emitting `.tsv.gz`) is affected. The footer is now written through
  the gzip codec, and `read_table()` gained a recovery path that decompresses
  the first gzip member and skips trailing bytes, so files already produced by
  <= 0.8.3 remain readable.

- **WPS: nucleosome repeat length (NRL) was a constant, not a measurement.**
  The Alu background profile covered only the ~300bp Alu body in 30 bins, so
  the DFT period grid was `300 / i` and the *only* index falling inside the
  nucleosomal search band was `i = 2` (150bp). Every sample therefore produced
  `nrl_bp = 150.0`, `periodicity_score = 0.3333` and `adjusted_score = 0.0`
  regardless of its data, and the documented "healthy NRL ~190bp, quality >
  0.7" was unreachable. The profile is now 2000bp (850bp flank + 300bp body +
  850bp flank) binned at 200 x 10bp, the DFT is zero-padded 8x, the search band
  is 140-250bp, and the deviation tolerance is the 50bp already documented
  (the code used 20bp, which forced `adjusted_score` to 0 given the pinned
  150bp NRL).

  > **Output change:** `{sample}.WPS_background.parquet` `nrl_bp`,
  > `nrl_deviation_bp`, `periodicity_score` and `adjusted_score` become
  > data-dependent. Earlier values are constants and must be discarded, not
  > compared.

- **UXM: the `X` (mixed-methylation) class was unreachable.** The CLI passed
  `methy_threshold = unmethy_threshold = 0.5`. Because the backend evaluates
  `ratio >= methy_threshold` first, every fragment collapsed into `M` or `U`
  and the published `X` column was identically `0.0` for every region of every
  sample. Thresholds are now `METHY_THRESHOLD = 0.75` / `UNMETHY_THRESHOLD =
  0.25`, matching the documented Loyfer et al. (2022) definition.

  > **Output change:** `{sample}.UXM.tsv` `X` becomes non-zero and `U`/`M`
  > shrink correspondingly. Models trained on the previous columns must be
  > refit.

- **region-MDS: E1 (first exon) selection ignored strand.** `identify_e1_regions`
  always chose the lowest start coordinate, so for every **minus-strand gene**
  the reported `mds_e1` was the gene's *last* exon — roughly half of a typical
  panel. E1 is now selected by transcription order (lowest start on `+`,
  highest on `-`). `write_gene_output` no longer re-derives E1 by coordinate;
  it reads the strand-aware `is_e1` flag, so `mds_e1` also stops silently
  falling through to the next covered exon when E1 has no fragments.

  > **Output change:** `{sample}.MDS.gene.tsv` `mds_e1` / `mds_e1_z` change for
  > all minus-strand genes. Earlier values are not comparable.

- **region-entropy crashed when the PON lacked a matching baseline.** The Rust
  `apply_pon_zscore` returns early *without writing an output file* if the PON
  has no `tfbs_baseline` / `atac_baseline` table. The Python caller then ran
  `load_entropy_tsv()` on the missing file, tripping its `assert df is not
  None`, and the raw Rust output was unlinked afterwards — losing the entropy
  results entirely. It now degrades to the documented no-PON behaviour
  (`z_score = 0`) with a warning.

- **Metadata footers parsed as data (`read_table`).** `{sample}.EndMotif1mer.tsv`
  appends `# c_fraction`, `# entropy`, `# c_bias` and `# sample` after the data
  rows, but `read_table()` called `pd.read_csv` without `comment="#"`. Those
  lines became data rows and `FeatureSerializer` propagated them into
  `features.motif.edm_1mer` as junk keys with NaN values. `read_table()` now
  defaults to `comment="#"` (callers may override).

  > **Output change:** `features.motif.edm_1mer` loses the four `"# ..."` keys.

- **The tool-level Nextflow path could not run at all.**
  `modules/local/krewlyzer/extract/main.nf` declared `path("*.json")` as a
  required output, but metadata moved from `.metadata.json` to
  `.metadata.tsv`/`.parquet` in **0.7.0**. The tool has not written a `.json`
  since, so the process failed on a missing required output. Unnoticed because
  `use_runall = true` is the default. Now emits the three real metadata
  variants as optional outputs, and the stub writes TSV to match.

- **Rust test suite did not compile.** `src/output_utils.rs` used
  `tempfile::tempdir` with no `[dev-dependencies]` section in `rust/Cargo.toml`
  and referenced `Arc` without importing it, so `cargo test` failed to build
  and no Rust unit test was running in CI. Also corrected the stale
  `gc_reference` bin-index test, which asserted a 68-bin ceiling although
  `get_length_bin_index` spans 60..999 across 188 bins.

- **`--generate-json` crashed on any output directory without a metadata
  table.** The metadata probe was the one call site that handed its resolver
  result straight to `read_table()` without an `is not None` guard, raising
  `AttributeError: 'NoneType' object has no attribute 'suffix'`. The
  format-matrix test always wrote a metadata table, so it never reached the
  branch; it now covers the absent case across tsv/tsv.gz/parquet.

- **E1-only FSC and FSC PON z-scoring were still skipped on compressed and
  Parquet runs.** `aggregate_by_gene()` returned the pre-conversion `.tsv` path
  even after `cleanup_intermediate_tsv()` had deleted it, so every caller
  guarding on `.exists()` saw a missing file. It now returns the path it
  actually wrote, which fixes the E1 guard, `apply_fsc_region_pon` and
  `apply_fsc_gene_pon` together; `outputs.fsc_gene` was additionally never
  resolved at all. The two "✓ … (with PON z-scores)" log lines no longer claim
  success when z-scoring bailed.

- Removed `src/krewlyzer.libs`, a broken symlink into a build sandbox
  (`/usr/local/lib/python3.11/dist-packages/`) committed by mistake.

- Restored `black` and `ruff` cleanliness. Both pass on `develop` but were
  broken by the changes above this line, and CI's lint job gates on them.

### Documentation

- Corrected feature documentation against the implementation: the inverted
  "higher MDS = tumor" summary in `motif.md`; mFSD LLR sigmas (`human()` is
  167/30 and 145/35, not 167/35 and 145/25), the canine/ssdna presets, their
  unreachability, and the `MIN_FOR_KS = 2` floor; the non-existent 20-500bp
  region-entropy window and its unusable absolute entropy bands; OCF's 1bp
  resolution and per-10,000 per-label normalization; the FSR channel table
  (FSR and FSC share one counter) and the fact that `total` spans 65-1000bp
  while only five channels are returned, so `channel / total` ratios do not
  sum to 1; and that WPS `z_vector` / `shape_score` / `z_amplitude` are
  documented but never emitted, while `apply_pon_zscore` silently yields
  `z = (0 - mean) / std`.

- Corrected three doc statements the pass above missed: `fsr.py`'s module
  docstring still listed the retired 65-99/100-149/150-259/260-399/400+ channel
  table (FSR reads FSC's per-bin counts, so it uses FSC's channels), and now
  also records that `short_frac` / `long_frac` divide by a `total` spanning
  65-1000bp; `estimate_periodicity`'s doc comment still claimed a 140-200bp
  search band after the NRL fix widened it to 140-250bp; and `mfsd.md` still
  asserted a KS floor of ≥5 in its tip and worked example, contradicting
  `MIN_FOR_KS = 2` and its own column reference.

  > Note: those retired FSR boundaries are not fictional — `GeneResult` in
  > `fsc.rs` still uses exactly that split, so `mono_nucl` means 150-259bp in
  > `FSC.gene`/`FSC.regions` but 150-220bp in `FSC`. Tracked separately.

## [0.8.3] - 2026-04-28

### Fixed
- **GIL Deadlock in Parallel Modules**: Wrapped all Rayon `par_iter()` calls in
  `py.allow_threads()` across `mfsd.rs`, `uxm.rs`, `extract_motif.rs`, and
  `region_mds.rs`. Previously, `pyo3-log` attempted to acquire the GIL from
  Rayon worker threads while the main thread held it, causing indefinite hangs
  on multi-threaded runs (observed as 16-hour wall time on IRIS HPC).
- **mFSD Silent Error Swallowing**: Replaced `Err(_) => continue` in BAM record
  iterator with a logged error breaker (max 1000 consecutive errors). Previously,
  corrupt BAM regions could cause infinite silent loops.
- **FILTER_MAF Substring Match**: Changed `sample_id in tsb` to exact match
  (`sample_id == tsb`) preventing `T01` from matching `T01-XS1`.
- **FILTER_MAF Comment Lines**: Stripped `#` comment lines from filtered MAF output
  in both multi-sample and single-sample modes.
- **mFSD 0-Variant Guard**: Added early exit at both Python (`wrapper.py`) and Rust
  layers when MAF has 0 data lines. Produces header-only TSV instead of attempting
  BAM access.
- **mFSD GC Correction Fallback**: When reference FASTA is unavailable or GC lookup
  fails for a region, GC correction is now skipped (weight=1.0) instead of silently
  using a hardcoded 50% GC.

### Added
- **mFSD BAM I/O Diagnostics**: Per-variant timing, BAM open/fetch latency logging,
  record counts, and slow-variant warnings (>30s). All diagnostics use structured
  `log` macros (visible with `--verbose`).
- **mFSD Header Constant**: Extracted 46-column TSV header into `MFSD_HEADER` module
  constant, eliminating duplication between normal output and 0-variant early-exit.

### Changed
- **Minimum Python**: `requires-python` raised from `>=3.8` to `>=3.10` (Python
  3.8 and 3.9 are EOL).
- **Minimum Rust**: Added `rust-version = "1.87"` MSRV to `Cargo.toml`.
- **Cargo Dependencies**: Updated 81 semver-compatible transitive dependencies
  (rayon 1.11→1.12, anyhow 1.0.100→1.0.102, flate2 1.1.5→1.1.9, etc.).
- **Diagnostic Logging**: Converted all `eprintln!` breadcrumbs inside parallel
  closures to structured `debug!`/`warn!` macros for proper timestamp/level
  formatting through Python's logging framework.

### Documentation
- **Developer Guide**: Added "PyO3 + Rayon GIL deadlock" Known Gotcha with correct
  and incorrect code examples.
- **Developer Guide**: Updated contributing checklist test count (244→357).

### Tests
- Added `test_mfsd_zero_variants` — verifies 0-variant input produces header-only TSV.
- Added `test_mfsd_maf_with_comment_lines` — verifies MAFs with `#` comment headers
  are parsed correctly.
- Total: 357 passed, 4 skipped.

## [0.8.2] - 2026-03-26

### Fixed
- **Region MDS Output Collision**: Fixed `Path.with_suffix()` compound-extension bug that
  caused `MDS.exon.tsv` and `MDS.gene.tsv` to both resolve to `MDS.tsv`, silently
  destroying per-exon and per-gene data. Affects standalone `region-mds`, `motif`, and
  `run-all` commands.
- **Motif Tracking Paths**: Fixed 5 additional `with_suffix()` bugs in motif output
  tracking (EndMotif, BreakPointMotif, MDS, MDS.ontarget, EndMotif1mer) that caused
  path collisions and silent PON z-score normalization failures.
- **Gene Format Conversion**: Region MDS gene output now correctly undergoes format
  conversion (Parquet/gzip) when no PON is provided.
- **MDS Z-score Logging**: Z-score append failures upgraded from `debug` to `warning`
  level to surface issues in production runs.

### Added
- **Compound Extension Tests**: 57 new parametrized tests (`test_compound_extension.py`)
  covering all 13 compound base names across TSV, Parquet, both formats, and roundtrip.
- **Developer Guide**: "Known Gotchas" section documenting the `Path.with_suffix()` anti-
  pattern with safe alternative and complete table of affected names.

### Changed
- **Nextflow Outputs**: Added missing Parquet emit declarations for TFBS sync (2), ATAC
  sync (2), ATAC/TFBS ontarget sync (2), and fsc_counts (4 — TSV+Parquet, off/on-target).
- **SLURM Script**: Tuned head process memory (16G→32G), queue size (100→200), added
  `--output_format both --compress_tsv true --verbose true` for 14K+ sample production runs.

## [0.8.1] - 2026-03-24

### Fixed
- **WPS Panel GC Correction**: Panel WPS now uses on-target GC correction factors instead
  of off-target. Panel anchors overlap capture regions, making on-target correction more
  accurate. Falls back to off-target factors when on-target unavailable.
- **Rust WPS Background**: Fixed `coitrees` metadata type mismatch in WPS background consumer
  (`wps.rs:1684`) — uses `.clone()` for cross-platform compatibility (returns `&usize` on
  macOS but `usize` on CI Linux).

### Changed
- **Dead Code Cleanup**: Removed 11 unused Python z-score functions from `pon_integration.py`
  (all replaced by Rust equivalents). Module reduced from 448 to 98 lines, 14 to 3 functions.
  Remaining: `load_pon_model`, `compute_nrl_zscore`, `compute_periodicity_zscore`.
- **GC Factor Resolution**: `gc_str`/`gc_ontarget_str` path resolution hoisted to a shared
  section in `unified_processor.py`, eliminating duplication between panel WPS and TFBS/ATAC.

### Added
- **build-pon Logging**: OCF on-target/off-target baseline status now logged during PON build.
- **sbatch Script**: `scripts/build_pon_unfiltered.sh` for building PON from high-coverage
  unfiltered BAMs on SLURM clusters.

### Data
- **PON Models Updated**: Rebuilt xs1/xs2 PON models for both `all_unique` and `duplex`
  variants with krewlyzer 0.8.x.

## [0.8.0] - 2026-03-17

### Added
- **On-target PON Z-scores**: Panel mode now computes on-target/off-target PON baselines
  for MDS, OCF, and FSD features, providing clinically-scoped z-scores in panel assays.
- **FSR On-target Output**: FSR now emits a separate `.FSR.ontarget.tsv` file in panel mode.
- **FSR Real Genomic Coordinates**: Region labels now reflect true genomic window coordinates
  instead of internal indices.

### Fixed
- **Output Format / Compress**: All output files now correctly respect `--output-format` and
  `--compress` flags (gzip compression, path handling, GC correction factors loading).
- **Rust GC Correction**: Added missing `PathBuf` import; fixed path handling for correction
  factor files.
- **Rust Clippy**: Replaced manual string strip with `strip_suffix` (`manual_strip` lint).

### Documentation
- Corrected stale FSR column names in `concepts.md` and `json-output.md`.
- Updated FSR on-target output docs and window/panel-mode descriptions.
- Documented `_core.pyi` stub maintenance requirements.

### CI
- **GitHub Actions Node.js 24**: Bumped `actions/checkout` v4→v5, `actions/setup-python` v5→v6,
  `actions/cache` v4→v5 to address Node.js 20 deprecation (enforced June 2, 2026).

## [0.7.0] - 2026-03-02

### Added
- **Configurable Output Formats**: `--output-format tsv|parquet|both` (default: `tsv`) controls
  all tabular feature outputs. `--compress` gzip-compresses TSV outputs (`.tsv.gz`).
  WPS outputs remain always-Parquet regardless of setting.

### Fixed
- **build-pon Intermediate Files**: Explicitly force `output_format="tsv"` and `compress=False`
  in all `process_sample()` calls within `build-pon` (both parallel and sequential paths).
  Prevents silent failure if default output format changes — intermediate files are internal
  scratch consumed by `pd.read_csv(sep="\t")`.
- **Feature Serializer**: Include `mds_z` in JSON output for the `from_outputs()` code path.
- **OCF Base File**: `OCF.tsv` = all reads (on + off combined), not off-target.
  `OCF.offtarget.tsv` is the true panel off-target score. Corrected in docs and code comments.
- **Rust wps.rs**: Remove erroneous `*` dereference on `node.metadata` (E0614 — `usize` is Copy).
- **Rust gc_correction.rs**: Prefix unused `valid_regions_path` param with `_` to silence
  compiler warning; parameter retained for API symmetry.
- **MkDocs Snippets**: Fix `--8<-- "CHANGELOG.md"` / `--8<-- "CONTRIBUTING.md"` broken includes
  by changing `pymdownx.snippets.base_path` from scalar `docs` to list `['.', 'docs']` so
  repo-root files resolve without path traversal blocked by CI deploy sandbox.

### Documentation
- **Post-0.6.0 Docs Audit** (12 files, 7 issue categories):
  - Fixed broken `--8<-- "../CHANGELOG.md"` / `--8<-- "../CONTRIBUTING.md"` snippet includes
  - Corrected outdated "no global `--output-format` flag" note in `cli/run-all.md`
  - Updated `metadata.json` → `metadata.tsv` across 7 files (8 references total)
  - Added WPS always-Parquet exception note to `reference/output-files.md`
  - Added build-pon intermediate TSV format note to `guides/building-pon.md`
  - Updated test count (248 → 244 + 4 skipped) and added CI lint steps to `developer-guide.md`
  - Added `--output_format` and `--compress` parameters to `nextflow/parameters.md`
- **Output Format Options section**: New section in `reference/output-files.md` documenting
  `--output-format`, `--compress`, WPS always-Parquet exception, and `--generate-json`
- **OCF Variant Clarification**: Added 3-variant table and note block in `reference/output-files.md`
  explaining `OCF.tsv` (all reads) vs `OCF.ontarget.tsv` vs `OCF.offtarget.tsv`
- **docs/index.md**: Replaced `:latest` Docker tag with explicit `:0.7.0` per release policy

### CI
- **Lint Job**: Added parallel `lint` job (`ruff · black · mypy · cargo clippy -- -D warnings`)
  running alongside tests on all push/PR events

## [0.6.0] - 2026-02-28

### Added
- **mFSD Base Quality Filtering**: `--min-baseq` / `-Q` (default 20) gates variant evidence by base quality
- **mFSD GC Correction**: Rust-native LOESS GC bias correction for variant fragment size distributions
- **mFSD Duplex Weighting**: Proper consensus fragment handling via `--duplex`
- **Region MDS `--sample-name`**: Consistent output naming without post-hoc rename
- **Feature Serializer**: Auto-load `fsc_counts`, `region_mds`, `uxm` in `from_outputs()`
- **IRIS Batch Submission**: `scripts/run_krewlyzer_iris.sh` for SLURM/IRIS cluster runs with `--generate_json`
- **nf-core Institutional Configs**: `custom_config_base` param and IRIS profile support
- **Versioned Documentation**: Implemented `mike` for dev/stable doc versions
- **Nextflow mfsd Module**: Full standalone params (`--reference`, `--correction-factors`, `--mapq`, `--minlen`, `--maxlen`, `--min-baseq`, `--duplex`, `--no-skip-duplicates`)
- **Nextflow runall**: `fsc_counts.tsv` output declaration, `--min-baseq` wired
- **mFSD Integration Tests**: 161 lines of new test coverage

### Fixed
- **mFSD MAF Parsing**: Header-based column lookup (fixes column-index mismatch with different MAF flavors)
- **Nextflow FILTER_MAF**: Complete overhaul — eliminated join operator blocking, replaced regex with substring match, fixed SyntaxError in versions.yml, dynamic maxForks for SLURM
- **Nextflow Workflow Streaming**: Fixed RUNALL blocking from `remainder:true`, `failOnMismatch`, channel round-robin; used `multiMap` for proper routing
- **Nextflow RUNALL Outputs**: Added 14 output declarations, fixed BreakPointMotif casing, explicit publishDir
- **Region MDS Nextflow**: `--sample-name` replaces `mv` workaround
- **Nextflow Config**: Executor queueSize placement, `-qs` CLI flag, global publishDir removal
- **WPS CLI Tests**: Fixed `--input` flag (was positional arg) — recovered 2 skipped tests
- **Pandas FutureWarning**: Fixed `pd.concat` with all-NA columns in PON test fixture

### Changed
- **Code Quality**: Black formatted 71 files, ruff fixed 129 lint errors, cargo clippy applied
- **Ruff Config**: Added `[tool.ruff]` to `pyproject.toml` with documented E402/F821 ignores
- **Agent Config**: `.agent/` → `.agent/rules/` with `alwaysApply` frontmatter

### Documentation
- **45-item Audit**: Corrections across 25 doc files including `.csv`→`.tsv` (7 files), `.WPS.tsv.gz`→`.parquet` (3 files), phantom `--output-format` removed, Docker versions→`X.Y.Z`, parameters.md 12→28, outputs.md 14→41, JSON schema corrected, developer guide Rust table 10→19, architecture pipeline signature updated
- **PDF Embedding**: Fixed rendering with mkdocs-pdf plugin

## [0.5.3] - 2026-02-06

### Documentation
- **Admonition Formatting**: Converted blockquotes to proper MkDocs admonitions across 10+ docs files for consistent styling
- **Table Rendering**: Fixed tables not rendering by adding required blank lines before table headers
- **LaTeX Formulas**: Fixed underscore escaping in math blocks (mFSD, FSR, WPS formulas)
- **Abbreviations**: Added glossary with auto-append for consistent acronym tooltips (cfDNA, WPS, etc.)
- **Docs CI**: Added PR validation trigger with `mkdocs build --strict` to catch issues before deployment

## [0.5.2] - 2026-02-05

### Added
- **Dual BAM Support (mFSD)**: New `--mfsd-bam` parameter in `run-all` to use a dedicated duplex BAM for mFSD while other features use the main all_unique BAM
  - Auto-duplex detection from filename patterns (`-duplex`, `_duplex`, `.duplex`)
  - Startup banner shows mFSD BAM path when specified
  - Nextflow: Added `mfsd_bam` column to samplesheet schema

### Fixed
- **Correction Factors Loading**: Fixed delimiter detection for `.correction_factors.tsv` files (CSV format with TSV extension)

### Documentation
- **Release Guide**: Added version format note (use `0.5.2` not `v0.5.2` in code)
- **mFSD docs**: Updated with dual BAM workflow examples
- **Samplesheet docs**: Added `mfsd_bam` column documentation
- **Footer**: Added site footer with author attribution and Antigravity acknowledgment
- **Theme**: Changed color scheme to blood-red (#ef5552) to match "krew" (blood) branding

## [0.5.1] - 2026-02-04

### Fixed
- **Docker Image**: Data folder now bundled in container (was missing in 0.5.0)
- **CI Tests**: Tests requiring bundled data now skip in PyPI installs via `@requires_data` marker

### Changed
- **Docker Tags**: Use versioned tags only (e.g., `:0.5.1`); no `:latest` tag published

### Documentation
- **Installation**: Added Singularity/Apptainer section for HPC clusters
- **Installation**: Clarified Docker uses release tags, not `:latest`
- **Nextflow Examples**: Added IRIS HPC cluster profile example (`-profile iris`)
- **Testing Guide**: Added Data Availability section explaining PyPI vs source
- **Structure**: Moved Changelog to Development section; removed duplicate files
- **Mermaid Diagrams**: Upgraded to `mkdocs-mermaid2` plugin for theme-aware rendering
- **Removed**: Full-site PDF export (unreliable rendering)

## [0.5.0] - 2026-02-02

### Added

#### PON Framework
- **`build-pon` command**: Generate PON models from cohort samples with FSD/WPS/OCF/MDS baselines
- **Bundled PON assets**: Pre-computed xs1/xs2 PON models for `all_unique` and `duplex` variants
- **`--pon-variant` flag**: Select between `all_unique` (max coverage) or `duplex` (highest accuracy) PON models
- **Duplex tag warning**: mFSD warns when `--duplex` is used but no cD tags found in BAM

#### Panel Mode (MSK-ACCESS)
- **Assay-aware asset resolution**: Auto-load targets, anchors, PON via `-A/--assay xs1|xs2`
- **On/Off-target splitting**: All tools produce separate `.ontarget.tsv` outputs
- **Gene-level FSC**: New `{sample}.FSC.gene.tsv` and `{sample}.FSC.regions.e1only.tsv`
- **Bait edge masking**: WPS `--bait-padding` to remove capture artifacts
- **`--skip-target-regions`**: Force WGS mode for panel assays

#### Duplex Sequencing
- **`--duplex` flag (mFSD)**: Enable family size (cD tag) weighting for duplex BAMs
- **LLR scoring**: Log-likelihood ratio classification for cross-species support
- **GC-weighted mFSD**: 5 new GC-corrected mean fragment size columns

#### Region-Based Analysis
- **Region Entropy**: TFBS/ATAC dual-output architecture with per-cluster entropy
- **Region MDS**: Per-gene Motif Diversity Score with E1-only filtering
- **Rust backend**: New `region_entropy.rs` for high-performance calculation

#### Feature Enhancements
- **Jagged Index**: 1-mer End Motif analysis with C-end fraction
- **WPS v2.0**: Hierarchical stacking, extended anchors, panel-specific normalization
- **Output formats**: `--format` flag (tsv/parquet/json) for all tools
- **`--generate-json`**: Unified JSON export with all features

#### Infrastructure
- **Git LFS**: Large files (.gz, .parquet, .bed) tracked via git-lfs
- **BGZF compression**: All BED outputs use block-gzip format
- **GC references**: Pre-computed Parquet format for GRCh37/GRCh38
- **Unified processor**: Single-pass Rust pipeline for Extract→Motif→FSC→FSD→WPS→OCF

### Changed

#### Nextflow Pipeline
- **nf-core compliance**: Refactored to shared INPUT_CHECK subworkflow
- **KREWLYZER_RUNALL**: Unified module with 30+ output channels
- **`pon_variant` parameter**: New pipeline parameter (default: `all_unique`)

#### CLI
- **9 tools with `--pon-variant`**: run-all, fsc, fsd, fsr, wps, ocf, motif, region-entropy, region-mds
- **Centralized asset resolution**: `resolve_pon_model()` and `resolve_target_regions()`
- **Filter flags**: `--mapq`, `--minlen`, `--maxlen`, `--skip-duplicates`, `--require-proper-pair`
- **Parallel processing**: `--threads` option across all tools

#### Data & Assets
- **Terminology**: Renamed "blacklist" to "exclude_regions" for inclusive language
- **Directory structure**: `data/{type}/{genome}/{variant}/` for organized assets
- **Memory optimization**: Parallel sample processing with spawn context in build-pon

### Fixed
- mFSD: Filter discordant reads with extreme TLEN values
- mFSD: Fix verbose mode hanging by moving debug logging outside parallel loop
- Proper pair detection for legacy BAMs without proper pair flags
- GC correction for gene-level FSC in panel mode
- CIGAR handling improvements for INDELs and complex variants
- BAM extraction for v1 ACCESS and bgzip output format

### Documentation
- **11 docs updated**: PON Variant Selection across pon.md, pipeline.md, usage.md, feature docs
- **Release Guide**: New `docs/advanced/release-guide.md` for version release process
- **Math rendering**: LaTeX formulas in all feature documentation
- **Glossary**: New terms and definitions

### Tests
- **28 new test files**: Unit, integration, and e2e coverage
- **4 PON variant tests**: test_asset_resolution.py
- **Real data tests**: test_real_data.py for end-to-end validation

## [0.3.2] - 2025-12-18

### Fixed
- **CI Build**: Removed `gfortran` and `scikit-misc` - GC correction now fully in Rust
- **FSC GC Correction**: Added `--gc-correct/--no-gc-correct` and `--verbose` flags to FSC CLI
- **Python LOESS Removed**: Removed `gc_correct()` from `helpers.py` and `postprocess.py`

### Changed
- **Dockerfile**: Removed `gfortran` dependency (no longer needed)
- **GitHub Actions**: Removed `gfortran` from CI workflows
- **Nextflow Modules**: Updated all container versions to `0.3.2`

## [0.3.1] - 2025-12-18

### Added
- **Rust LOESS GC Correction**: New `rust/src/gc_correction.rs` module using the `lowess` crate
  - Per-fragment-type correction (short, intermediate, long)
  - Configurable LOESS parameters (fraction, iterations, delta)
- **FSR GC Correction**: `--gc-correct/--no-gc-correct` flag (default: **True**)
  - Uses corrected counts from Rust before calculating ratios
  - `--verbose` flag for detailed logging
- **WPS GC Correction**: `--gc-correct/--no-gc-correct` flag (default: **True**)
  - `--reference, -r`: Reference FASTA for computing region GC content
  - FASTA-based GC computation using rust-htslib::faidx
  - Graceful fallback if reference not provided

### Changed
- **FSC Rust Backend**: Added `count_fragments_gc_corrected()` function for integrated GC correction
- **WPS Rust Backend**: Updated `calculate_wps()` with `reference_path`, `gc_correct`, `verbose` parameters
- **lowess Dependency**: Updated from 0.3 to 0.4 for improved API

### Documentation
- Updated `docs/features/fsr.md` and `docs/features/wps.md` with GC correction options


## [0.3.0] - 2025-12-16

### Added
- **mFSD Variant Type Support**: Now handles all small variant types:
  - SNV (single nucleotide)
  - MNV (multi-nucleotide)
  - Insertion
  - Deletion
  - Complex (substitution + indel)
- **4-Way Fragment Classification**: Fragments classified as REF, ALT, NonREF, or N (low quality)
- **Comprehensive Statistics**: 6 pairwise KS comparisons (ALT-REF, ALT-NonREF, etc.)
- **Derived Metrics**: VAF_Proxy, Error_Rate, N_Rate, Size_Ratio, Quality_Score
- **Quality Flags**: ALT_Confidence (HIGH/LOW/NONE), KS_Valid
- **Distributions Output**: `--output-distributions` flag generates per-variant size distributions
- **Verbose Logging**: `--verbose` flag for debug-level logging with variant type breakdown
- **MRD Support**: Proper handling of low fragment counts (1-2) common in MRD settings

### Changed
- **BREAKING**: mFSD output format changed from 11 columns to 39 columns
- **Nextflow MFSD**: Distributions and verbose logging enabled by default
- **Fragment Counting**: Now counts fragments (R1 only) instead of reads to avoid double-counting

### Fixed
- **CIGAR Handling**: Improved sequence extraction for INDELs and complex variants

## [0.2.3] - 2025-12-16

### Changed

- **Nextflow Pipeline**: Added `FILTER_MAF` module for multi-sample MAF filtering:
  - New `maf` and `single_sample_maf` columns in samplesheet
  - Filters MAF by `Tumor_Sample_Barcode` matching sample ID (regex: `.*sample_id.*`)
  - `single_sample_maf=true` bypasses filtering for per-sample MAFs
  - Skips MFSD when filtered MAF has zero variants (with warning)
  - Memory-efficient streaming for large MAF files (100s of MBs)
  - Outputs filtered MAF + mFSD results
- **Nextflow Modules**: Updated all container versions to `0.2.3`

## [0.2.2] - 2025-12-15

### Changed
- **Project Structure**: Migrated to recommended maturin "src layout" for better Python/Rust separation:
  - Python code moved from `krewlyzer/` to `src/krewlyzer/`
  - Rust code moved from `krewlyzer-core/` to `rust/`
  - Single `rust/Cargo.toml` (removed duplicate root `Cargo.toml`)
  - Rust module now imports as `krewlyzer._core` (private)
- **Dockerfile**: Rewritten as multi-stage build for smaller image size (~200MB vs ~1GB); amd64 only
- **OCI Labels**: Added container metadata for GitHub Container Registry

### Fixed
- **Distribution Compatibility**: Updated release workflow to build `manylinux_2_28` wheels (compatible with RHEL 8+, AlmaLinux 8, etc.)
- **Source Builds**: Included `clang` and `llvm-devel` in build environment for `bindgen`/`hts-sys`
- **Docker Build**: Added `patchelf` to maturin installation for Linux wheel building
- **Test Imports**: Updated test files to use new `krewlyzer._core` import path
- **CI OpenSSL**: Use system OpenSSL (`OPENSSL_NO_VENDOR=1`) instead of building from source
- **CI Python Versions**: Build wheels for Python 3.10, 3.11, 3.12 in release workflow
- **Documentation**: Updated logo paths for new `src/` layout

## [0.2.1] - 2025-12-15

### Fixed
- **Rust Compilation**: Resolved cross-platform build issues with `coitrees` metadata types (`usize` vs `&usize`) by using explicit `.to_owned()` conversion. 
- **CI Build**: Added `gfortran`, `clang`, and `libclang-dev` to CI workflows to fix `scikit-misc` and `rust-htslib` compilation failures.
- **Permission Errors**: CI scripts now robustly handle `sudo` permissions when installing system dependencies.

## [0.2.0] - 2025-12-12

### Added
- **Unified Engine**: New high-performance Rust core (`krewlyzer-core`) that processes Extract, Motif, FSC, FSD, WPS, and OCF in a single parallelized pass.
- **Fragment Extraction**: dedicated `extract` command (via Rust) to convert BAM to BED with configurable filters.
- **Extract Documentation**: New `docs/features/extract.md` detailing extraction logic and JSON metadata.
- **Calculation Details**: Comprehensive formulas and interpretation guides added to all feature documentation.
- **Root Cargo.toml**: Added to support standard `maturin` builds for the hybrid Python-Rust package.

### Changed
- **Performance**: Significant speedup (3-4x) for end-to-end analysis due to multi-threaded processing and single-pass I/O.
- **Build System**: Migrated to `maturin` backend for robust Rust extension compilation.
- **CLI (`run-all`)**: Now defaults to the Unified Engine.
- **CLI Filters**: Added `--mapq`, `--minlen`, `--maxlen`, `--skip-duplicates`, `--require-proper-pair` flags to `run-all`, `extract`, and `motif`.
- **Motif Outputs**: Renamed output files to use `.tsv` extension consistently (e.g., `{sample}.EndMotif.tsv`).
- **Data Handling**: `motif` now uses the unified engine, eliminating the need for `bedtools` binary entirely.
- **Documentation**: Updated `README.md`, `usage.md`, and `pipeline.md` to reflect the new workflow.
    - Corrected `pipeline.md` samplesheet format documentation to match Nextflow schema.
    - Updated `usage.md` and feature docs to correctly specify output directory arguments.

### Fixed
- **Test Suite**: Cleaned up `tests/` directory, removing obsolete scripts and fixing integration tests (`test_science.py`, `test_run_all_unified_wrapper.py`).
- **Validation**: Fixed BAM header issues in tests.

### Removed
- **Legacy Python Backends**: Removed pure Python implementations of `extract`, `motif`, `fsc`, `fsd`, ensuring all paths use the unified Rust core.
- **Validation Artifacts**: Deleted temporary validation scripts and data.

## [0.1.7] - 2025-11-26

### Fixed
- **PyPI Metadata**: Added `readme` and `license` fields to `pyproject.toml` to ensure the long description is correctly displayed on PyPI.

## [0.1.6] - 2025-11-26

### Fixed
- **Docker Build**: Removed `libatlas-base-dev` dependency from `Dockerfile` as it is not available in the `python:3.10-slim` (Debian Trixie) base image.

## [0.1.5] - 2025-11-26

### Fixed
- **Docker Publishing**: Switched to `GITHUB_TOKEN` for GHCR authentication to fix permission issues.
- **PyPI Publishing**: Added `skip-existing: true` to handle existing versions gracefully.
- **CI/CD**: Added build checks for Python package and Docker image to PR workflows.

## [0.1.4] - 2025-11-26

### Fixed
- **Test Dependencies**: Removed unused `pybedtools` imports from `fsr.py`, `fsd.py`, `uxm.py`, and `fsc.py` which were causing `ImportError` in CI environments where `pybedtools` is not installed.

## [0.1.3] - 2025-11-26

### Changed
- **Dependency Reduction**: Removed `pybedtools` dependency.
- **Refactor**: `motif.py` now uses `pandas` for blacklist filtering and sorting, removing the need for `bedtools` binary.
- **CI/CD**: Added `pytest` and `pytest-mock` to `test` optional dependencies in `pyproject.toml`.

## [0.1.2] - 2025-11-26

### Added
- **Mutant Fragment Size Distribution (`mfsd`)**: New module to compare fragment size distributions of mutant vs. wild-type reads using VCF/MAF input.
- **Enhanced Fragment Size Ratios (`fsr`)**: Added "Ultra-Short" (<100bp) ratio bin.
- **Documentation**: Comprehensive MkDocs website (`docs/`) with material theme.
- **Pipeline**: `run-all` command now supports `--variant-input` for `mfsd` analysis.
- **Nextflow**: Pipeline updated to support optional variant input in samplesheet.

### Changed
- Updated `README.md` to point to the new documentation site.
- Added `mkdocs` and `mkdocs-material` as optional dependencies.
