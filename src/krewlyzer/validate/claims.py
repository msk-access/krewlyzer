"""Numeric constants that documentation, code and this registry must agree on.

Most of the audit that produced the output-contract gate was not finding broken
code. It was finding places where a document stated a number the implementation
had since changed -- a tolerance of 20 documented as 50, a search band of
140-200 documented as 150-250, size channels that had been retired a year
earlier. Each was individually harmless and collectively meant the docs could
not be trusted to describe the tool.

Prose cannot enforce that. A test can: every entry below names a constant, the
value it is supposed to have, and where the implementation defines it. Change
the code without changing the registry and the test fails; change the registry
without changing the code and it fails too.

Two registries, because reality has warts:

* :data:`CLAIMS` -- constants that must hold. The ordinary case.
* :data:`KNOWN_DIVERGENCES` -- places where two parts of the codebase
  disagree *today*, recorded with why it matters. These assert that the
  disagreement is still present, so resolving one fails the test and forces
  the entry to be removed rather than left to rot.
"""

from __future__ import annotations

import importlib
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Tuple, Union

_RUST_SRC = Path(__file__).resolve().parents[3] / "rust" / "src"


class ConstantNotFound(LookupError):
    """A referenced constant is absent.

    Raised rather than skipped: a renamed constant is exactly the drift this
    registry exists to catch, and silently passing would defeat it.
    """


@dataclass(frozen=True)
class RustConst:
    """A `const NAME: type = value;` in a Rust source file."""

    file: str
    name: str

    def resolve(self) -> str:
        path = _RUST_SRC / self.file
        if not path.exists():
            raise ConstantNotFound(f"{self.file} does not exist")
        pattern = re.compile(
            rf"const\s+{re.escape(self.name)}\s*:\s*[A-Za-z0-9_:<>]+\s*=\s*([^;]+);"
        )
        match = pattern.search(path.read_text())
        if match is None:
            raise ConstantNotFound(f"const {self.name} not found in {self.file}")
        return match.group(1).strip()


@dataclass(frozen=True)
class RustPattern:
    """A literal that must appear in a Rust file, for things that are not consts.

    The FSC channel boundaries are inline comparisons rather than named
    constants, so there is nothing to look up -- only a shape to pin.
    """

    file: str
    pattern: str
    description: str

    def resolve(self) -> str:
        path = _RUST_SRC / self.file
        if not path.exists():
            raise ConstantNotFound(f"{self.file} does not exist")
        found = re.findall(self.pattern, path.read_text())
        if not found:
            raise ConstantNotFound(
                f"pattern for {self.description} not found in {self.file}"
            )
        return ",".join(found)


@dataclass(frozen=True)
class PyConst:
    """A module-level constant in the Python package."""

    module: str
    name: str

    def resolve(self) -> str:
        try:
            module = importlib.import_module(self.module)
        except ImportError as exc:
            # A moved or renamed module is drift too; surface it as such rather
            # than letting an ImportError read as an environment problem.
            raise ConstantNotFound(f"cannot import {self.module}: {exc}") from exc
        if not hasattr(module, self.name):
            raise ConstantNotFound(f"{self.module}.{self.name} not found")
        return str(getattr(module, self.name))


ImplRef = Union[RustConst, RustPattern, PyConst]


@dataclass(frozen=True)
class Claim:
    id: str
    value: str
    impl: ImplRef
    why: str


@dataclass(frozen=True)
class Divergence:
    """Two places that should agree and do not."""

    id: str
    left: ImplRef
    left_value: str
    right: ImplRef
    right_value: str
    why: str


# ---------------------------------------------------------------------------
# Constants that must hold
# ---------------------------------------------------------------------------

CLAIMS: Tuple[Claim, ...] = (
    # -- WPS background periodicity ----------------------------------------
    # The whole NRL family was constant before these values changed. Pinning
    # them means a future edit to the window cannot silently re-degenerate the
    # metric: the DFT grid is n_fft * BIN_SIZE / i, so the search band and the
    # padding together decide how many periods are even reachable.
    # Pinned as the expression rather than 2000: the derivation is the point,
    # and FLANK_BP and ALU_BODY_BP are pinned separately below, so the
    # effective 850*2 + 300 = 2000 is fully constrained either way.
    Claim(
        "wps.background.profile_length",
        "Self::FLANK_BP * 2 + Self::ALU_BODY_BP",
        RustConst("wps.rs", "PROFILE_LENGTH"),
        "300bp of Alu body alone admitted exactly one period inside the "
        "nucleosomal band, pinning nrl_bp at 150.0 for every sample",
    ),
    # -- Fragment ends ------------------------------------------------------
    Claim(
        "fragment.marianas_trim",
        "3",
        RustConst("fragment.rs", "MARIANAS_TRIM"),
        "the bases put back at each end of an XS1 fragment, which the extract, mFSD, quickstart "
        "and output-files pages quote",
    ),
    Claim(
        "fragment.read_kmer",
        "8",
        RustConst("fragment.rs", "READ_KMER"),
        "the bases of each read's end the fragments file holds, 2 bits each in 16",
    ),
    Claim(
        "fragments.row_group_rows",
        "1_000_000",
        RustConst("fragments.rs", "ROW_GROUP_ROWS"),
        "the most rows a row group of the fragments file holds",
    ),
    Claim(
        "fragments.export_bytes",
        "17",
        PyConst("krewlyzer.core.sample_processor", "FRAGMENT_EXPORT_BYTES"),
        "the bytes a fragment the check for room before `--fragment-export` counts with, which "
        "the extract page quotes",
    ),
    # -- WPS protection windows ---------------------------------------------
    # The half-width p of the protection window. The window itself is the
    # 2p + 1 bases [x - p, x + p] (#83), so docs/features/core/wps.md quotes
    # 121 and 17 bases; a doc that says 120 or 16 describes the convention
    # through 0.9.2.
    Claim(
        "wps.nuc_window",
        "60",
        RustPattern(
            "wps.rs", r"nuc_window: (\d+),", "WPS-Nuc protection half-window p"
        ),
        "the docs quoted a 120bp window, which no symmetric window around a "
        "single base can be; the window is 2p + 1 = 121 bases",
    ),
    Claim(
        "wps.tf_window",
        "8",
        RustPattern("wps.rs", r"tf_window: (\d+),", "WPS-TF protection half-window p"),
        "quoted as 16bp; the window is 2p + 1 = 17 bases",
    ),
    # -- WPS reach ----------------------------------------------------------
    # docs/features/core/wps.md quotes the reach of an on-target fragment, 239 and 87 bp: the
    # longest fragment a stream counts, less one, plus the half-window above
    # (`WpsConfig::reach_nuc`, `reach_tf`). The longest ones are pinned here.
    Claim(
        "wps.nuc_max_length",
        "180",
        RustPattern(
            "wps.rs", r"nuc_secondary_max: (\d+),", "longest WPS-Nuc fragment, bp"
        ),
        "with nuc_window, the 239 bp nucleosome reach the docs quote",
    ),
    Claim(
        "wps.tf_max_length",
        "80",
        RustPattern("wps.rs", r"tf_max: (\d+),", "longest WPS-TF fragment, bp"),
        "with tf_window, the 87 bp TF reach the docs quote",
    ),
    Claim(
        "wps.phase_max_lag",
        "30",
        RustConst("wps.rs", "PHASE_MAX_LAG"),
        "the +/-30 search, and twice it the 60 bins in common a shift needs, which "
        "docs/reference/output-files.md quotes",
    ),
    # -- WPS profile binning ------------------------------------------------
    # Three numbers that have to stay consistent or every WPS figure silently
    # rescales. The report plotted the bin index and labelled the axis "bp",
    # so a TSS dip at bin +15 read as +15 bp when it is +150, and a +-1000 bp
    # window read as +-100. Fixed by scaling with WPS_BIN_BP; pinned here so
    # changing the window or the bin count fails a test instead of quietly
    # making the axis wrong again in the other direction.
    Claim(
        "wps.anchor.num_bins",
        "200",
        RustConst("wps.rs", "NUM_BINS"),
        "profile length for every WPS table; the plots derive the centre from it",
    ),
    Claim(
        "wps.anchor.window_size_bp",
        "2000",
        RustConst("wps.rs", "WINDOW_SIZE"),
        "anchors are 1bp points expanded to +-1000bp; halved, this is the axis range",
    ),
    Claim(
        "wps.plot.bin_bp",
        "10",
        PyConst("krewlyzer.validate.plots", "WPS_BIN_BP"),
        "WINDOW_SIZE / NUM_BINS; the factor the WPS x-axes were missing",
    ),
    Claim(
        "wps.background.flank_bp",
        "850",
        RustConst("wps.rs", "FLANK_BP"),
        "spans ~10 nucleosome repeats either side of the Alu body",
    ),
    Claim(
        "wps.background.alu_body_bp",
        "300",
        RustConst("wps.rs", "ALU_BODY_BP"),
        "length of the Alu consensus the profile is stacked on",
    ),
    Claim(
        "wps.background.pad_factor",
        "8",
        RustConst("wps.rs", "PAD_FACTOR"),
        "zero-padding sets the DFT grid spacing; without it the reachable "
        "periods are too coarse to resolve 190bp",
    ),
    Claim(
        "wps.expected_nrl_bp",
        "190.0",
        RustConst("wps.rs", "EXPECTED_NRL_BP"),
        "healthy chromatin nucleosome repeat length (Snyder et al. 2016)",
    ),
    Claim(
        "wps.nrl_tolerance_bp",
        "50.0",
        RustConst("wps.rs", "TOLERANCE_BP"),
        "documented tolerance; the code used 20 while docs said 50, which "
        "drove adjusted_score to 0 for every sample",
    ),
    # -- GC correction ------------------------------------------------------
    Claim(
        "gc.length_bins",
        "188",
        RustConst("gc_correction.rs", "NUM_BINS"),
        "5bp bins spanning 60-999bp; see the divergence below",
    ),
    Claim(
        "gc.observed_bin_floor",
        "60",
        RustPattern(
            "extract_motif.rs",
            r"\(length\.saturating_sub\((\d+)\) / \d+\)",
            "GC observation length-bin floor",
        ),
        "the GC guide's first observed length bin starts here",
    ),
    Claim(
        "gc.observed_bin_width",
        "5",
        RustPattern(
            "extract_motif.rs",
            r"\(length\.saturating_sub\(\d+\) / (\d+)\)",
            "GC observation length-bin width",
        ),
        "the GC guide's observed length bins are this wide",
    ),
    Claim(
        "gc.fit_min_count",
        "50",
        RustPattern(
            "gc_correction.rs",
            r"if obs > (\d+)\.0 && exp > \1\.0",
            "GC fit's per-cell count floor, the same for observed and expected",
        ),
        "a GC percent is a fit point only where both counts exceed this",
    ),
    Claim(
        "gc.fit_min_points",
        "10",
        RustPattern(
            "gc_correction.rs", r"if n_points < (\d+) \{", "GC fit's point floor"
        ),
        "a length bin with fewer fit points is not fitted; a sparse panel's "
        "on-target fragments fit no model, and scoring is refused",
    ),
    Claim(
        "gc.loess_fraction",
        "0.3",
        RustPattern("gc_correction.rs", r"fraction: ([0-9.]+),\s+//", "LOESS fraction"),
        "share of a length bin's fit points each local fit uses (GC guide)",
    ),
    Claim(
        "gc.loess_iterations",
        "3",
        RustPattern("gc_correction.rs", r"iterations: (\d+),\s+//", "LOESS iterations"),
        "robustness iterations, which down-weight outlying GC points (GC guide)",
    ),
    Claim(
        "gc.loess_delta",
        "0.01",
        RustPattern("gc_correction.rs", r"delta: ([0-9.]+),\s+//", "LOESS delta"),
        "a GC point within this distance of the last one fitted is interpolated (GC guide)",
    ),
    # -- GC model (no feature uses it yet) ------------------------------------
    Claim(
        "gc_model.gc_definition_version",
        "1",
        RustConst("gc_model.rs", "GC_DEFINITION_VERSION"),
        "the GC guide names version 1 as the rule that a base other than A, C, G or T "
        "voids the key only inside the trimmed window; changing the rule must bump it",
    ),
    Claim(
        "gc_model.min_trimmed_window",
        "20",
        RustConst("gc_model.rs", "MIN_TRIMMED_WINDOW"),
        "a fragment shorter than 2k + 20 bp has no GC key (GC guide)",
    ),
    Claim(
        "gc_model.default_trim_k",
        "10",
        RustConst("gc_model.rs", "DEFAULT_TRIM_K"),
        "bp trimmed from each end of the insert before counting GC (GC guide)",
    ),
    Claim(
        "gc_model.length_min",
        "20",
        RustConst("gc_model.rs", "LENGTH_MIN"),
        "the floor of the model's lengths: at trim k they run from max(20, 2k + 20), "
        "so from 40 bp at the default trim (GC guide)",
    ),
    Claim(
        "gc_model.length_max",
        "1000",
        RustConst("gc_model.rs", "LENGTH_MAX"),
        "the model's longest fragment length (GC guide)",
    ),
    Claim(
        "gc_model.support_share",
        "0.995",
        RustConst("gc_model.rs", "SUPPORT_SHARE"),
        "each length's support holds this share of the territory's expected windows "
        "(GC guide)",
    ),
    Claim(
        "gc_model.default_bandwidth_length_bp",
        "5.0",
        RustConst("gc_model.rs", "DEFAULT_BANDWIDTH_LENGTH_BP"),
        "the smoother's SD along length (GC guide)",
    ),
    Claim(
        "gc_model.default_bandwidth_gc",
        "0.02",
        RustConst("gc_model.rs", "DEFAULT_BANDWIDTH_GC"),
        "the smoother's SD along GC fraction (GC guide)",
    ),
    Claim(
        "gc_model.fit_version",
        "2",
        RustConst("gc_model.rs", "FIT_VERSION"),
        "in the compatibility hash, so a PON fitted one way never matches a sample "
        "fitted another (GC guide)",
    ),
    Claim(
        "gc_model.kernel_reach_sd",
        "4.0",
        RustConst("gc_model.rs", "KERNEL_REACH_SD"),
        "the smoother reads nothing beyond this many SDs, so a fit with a length that has "
        "no fragment in reach is refused rather than extrapolated (GC guide)",
    ),
    Claim(
        "gc_model.min_fragments_behind",
        "2512.0",
        RustConst("gc_model.rs", "MIN_FRAGMENTS_BEHIND"),
        "a length with fewer behind it is smoothed over more neighbours (GC guide)",
    ),
    Claim(
        "gc_reference.target_flank",
        "20_000",
        RustConst("gc_reference.rs", "TARGET_FLANK"),
        "off target, the model leaves out everything within 20,000 bases of a target (GC guide)",
    ),
    Claim(
        "gc_model.weight_cap",
        "10.0",
        RustConst("gc_model.rs", "WEIGHT_CAP"),
        "raw weights are capped to [1/10, 10] before each length is normalised (GC guide)",
    ),
    Claim(
        "gc_model.min_fit_fragments",
        "100_000",
        RustConst("gc_model.rs", "MIN_FIT_FRAGMENTS"),
        "below this many fragments there is no model, not weights of 1 (GC guide)",
    ),
    Claim(
        "gc_model.truth_share",
        "0.98",
        RustConst("gc_model.rs", "TRUTH_SHARE"),
        "the truth tests' bar: the share of fragments in cells within 5% of the true "
        "correction (decision record `gc-model.md`)",
    ),
    # -- PON sigma floor --------------------------------------------------
    Claim(
        "pon.sigma_floor",
        "1e-9",
        RustConst("pon_builder.rs", "SIGMA_FLOOR"),
        "below this a spread is float residue, not a measurement. Defined in "
        "the Rust builder and mirrored by `pon/model.py::SIGMA_FLOOR` for the "
        "read side; the two must not drift, because one refuses to write a "
        "residue sigma and the other refuses to divide by one",
    ),
    # -- FSD ------------------------------------------------------------------
    Claim(
        "fsd.bin_range",
        "65..400",
        RustPattern(
            "fsd.rs",
            r"for s in \((\d+\.\.\d+)\)\.step_by\(5\)",
            "the FSD histogram's bin range",
        ),
        "the histogram bins [65, 400) in 67 steps of 5, while the length "
        "*filter* admits 65-1000. meaning.py quoted the filter range as the "
        "histogram range, which makes `total` look like it covers fragments "
        "it excludes entirely",
    ),
    # -- mFSD ---------------------------------------------------------------
    Claim(
        "mfsd.min_for_ks",
        "2",
        RustConst("mfsd.rs", "MIN_FOR_KS"),
        "mfsd.md claimed 5 in two places while the code used 2, so a worked "
        "example printed a KS_Valid the tool cannot produce",
    ),
    # -- MDS ----------------------------------------------------------------
    Claim(
        "mds.entropy_normaliser",
        "8.0",
        RustPattern(
            "motif_utils.rs",
            r"entropy\s*/\s*([\d.]+)\s*\n\}",
            "MDS entropy normaliser",
        ),
        "log2(256): divides raw 4-mer entropy so MDS lands in [0, 1]. "
        "region-mds.md documented the raw 6.0-8.0 bit scale in its formula "
        "section while its own clinical table quoted 0.95-1.0 -- the page "
        "disagreed with itself, and a threshold built from the former is out "
        "by a factor of 8",
    ),
    # -- UXM ----------------------------------------------------------------
    # These were 0.5/0.5 at the call site for a year, which made the X class
    # unreachable because the backend tests >= methy first.
    Claim(
        "uxm.methylated_threshold",
        "0.75",
        PyConst("krewlyzer.uxm", "METHY_THRESHOLD"),
        "at or above this a read is M; equal thresholds make X unreachable",
    ),
    Claim(
        "uxm.unmethylated_threshold",
        "0.25",
        PyConst("krewlyzer.uxm", "UNMETHY_THRESHOLD"),
        "at or below this a read is U; the gap between the two is the X class",
    ),
    Claim(
        "uxm.min_cpg",
        "1",
        PyConst("krewlyzer.uxm", "MIN_CPG"),
        "a read is classified once it carries this many CpG calls; uxm.md says one is enough",
    ),
    Claim(
        "uxm.map_quality",
        "20",
        PyConst("krewlyzer.uxm", "MAP_QUALITY"),
        "reads below this mapping quality are skipped; uxm.md says 20, fixed",
    ),
    # The gate lets U + X + M miss 1 by the rounding of this many decimals, so it must be the
    # number UXM's writer rounds to. One entry per side, so the two cannot drift apart.
    Claim(
        "uxm.share_decimals.gate",
        "6",
        PyConst("krewlyzer.validate.checks", "UXM_SHARE_DECIMALS"),
        "the decimals `uxm_shares_follow_total` assumes U, X and M were written at",
    ),
    Claim(
        "uxm.share_decimals.writer",
        "6",
        RustPattern(
            "output_utils.rs",
            r"pub fn fmt6\(value: f64\) -> String \{\s*if value\.is_finite\(\) \{\s*"
            r'format!\("\{:\.(\d+)\}"',
            "the decimals fmt6 writes UXM's shares at",
        ),
        "the decimals UXM writes U, X and M at; the gate's tolerance assumes them",
    ),
    Claim(
        "fsc.ratio_decimals.gate",
        "4",
        PyConst("krewlyzer.validate.checks", "FSC_RATIO_DECIMALS"),
        "the decimals `fsc_gene_ratios_sum_to_one` assumes the six ratios were written at",
    ),
    Claim(
        "fsc.ratio_decimals.writer",
        "4,4",
        RustPattern(
            "fsc.rs",
            # Seven counts, then six ratios that must share the first one's decimals.
            r"(?:\\t\{:\.2\}){7}\\t\{:\.(\d+)\}(?:\\t\{:\.\1\}){5}",
            "the decimals the gene and region writers write their six ratios at",
        ),
        "the decimals FSC.gene and FSC.regions carry their six ratios at; the gate's "
        "tolerance assumes them",
    ),
    # -- FSC channels -------------------------------------------------------
    # Non-overlapping by design: overlapping channels would make the ML
    # features collinear.
    #
    # There is one entry here because there is now one definition. The genome
    # and gene paths used to carry separate inline comparison chains and had
    # drifted apart; both now call `SizeChannel::of`. If a second set of bounds
    # reappears anywhere, this claim keeps matching the shared one and says
    # nothing -- which is why `fsc_gene_ratios_sum_to_one` checks the emitted
    # values too.
    Claim(
        "fsc.channel_upper_bounds",
        "100,149,220,260,400,1000",
        RustPattern(
            "fsc.rs",
            r"\d+\.\.=(\d+)\s*=>\s*Some\(Self::",
            "SizeChannel::of upper bounds",
        ),
        "the six documented FSC channels, shared by genome bins and genes",
    ),
    # -- PON --------------------------------------------------------------
    # `docs/cli/index.md` quotes this in the validate-pon table, and the
    # builder and the gate enforce it in different files -- so the three can
    # drift unless something ties them together.
    Claim(
        "pon.min_samples_per_key",
        "3",
        PyConst("krewlyzer.pon.build", "MIN_SAMPLES_PER_KEY"),
        "an entry backed by fewer samples is an anecdote, and its sigma is "
        "the difference between two numbers",
    ),
    Claim(
        "pon.gate.min_samples",
        "3",
        PyConst("krewlyzer.validate.pon_gate", "MIN_SAMPLES"),
        "the gate must enforce the same floor the builder applies, or one of "
        "them is decoration",
    ),
    # The version guard is the first thing an upgrading user meets: a PON built
    # below this floor is refused outright. README.md, docs/reference/pon-models.md
    # and the release guide all quote the floor and the escape hatch, and the
    # guide's Phase 2.8 turns on whether the floor moved -- so a bump that misses
    # one of them tells somebody to rebuild against the wrong version.
    Claim(
        "pon.min_version",
        "(0, 9, 0)",
        PyConst("krewlyzer.pon.provenance", "MIN_PON_VERSION"),
        "0.9.0 changed what the features mean; a PON below this floor is "
        "refused rather than silently scored against",
    ),
    Claim(
        "gc.contig_mismatch_warn_share",
        "0.01",
        PyConst("krewlyzer.core.gc_assets", "CONTIG_MISMATCH_WARN_SHARE"),
        "extract warns and records above this share; their GC is unresolved",
    ),
    Claim(
        "pon.allow_old_env",
        "KREWLYZER_ALLOW_OLD_PON",
        PyConst("krewlyzer.pon.provenance", "ALLOW_OLD_PON_ENV"),
        "the documented escape hatch; a renamed variable would leave the docs "
        "advertising an override that does nothing",
    ),
    Claim(
        "fsc.continue_n.wgs",
        "50",
        PyConst("krewlyzer.core.fsc_processor", "WGS_CONTINUE_N"),
        "the FSC/FSR CLI docs quote it as the WGS default; 5 Mb arm-scale windows",
    ),
    Claim(
        "fsc.continue_n.panel",
        "1",
        PyConst("krewlyzer.core.fsc_processor", "PANEL_CONTINUE_N"),
        "the panel default; the single tools used 50 here, so their panel tables "
        "held 1/50th of run-all's rows",
    ),
    # -- Region file reader -------------------------------------------------------
    Claim(
        "targets.max_coord",
        "i32::MAX as u64",
        RustConst("region_file.rs", "MAX_COORD"),
        "a position in a BAM is an i32, so no base lies past it; the reader's "
        "error, the CHANGELOG and _core.pyi quote it as "
        "2147483647 (targets.max_coord_in_error)",
    ),
    Claim(
        "targets.max_coord_in_error",
        "2147483647",
        RustPattern(
            "region_file.rs",
            r'malformed\("a coordinate is larger than (\d+)"\)',
            "the coordinate limit the region file reader's error names",
        ),
        "i32::MAX, spelled out because the error's reason is a static string: "
        "it must name the MAX_COORD the reader applies (targets.max_coord)",
    ),
)


# ---------------------------------------------------------------------------
# Disagreements that exist today
# ---------------------------------------------------------------------------

KNOWN_DIVERGENCES: Tuple[Divergence, ...] = (
    Divergence(
        "gc.length_bin_ceiling",
        left=RustConst("gc_correction.rs", "NUM_BINS"),
        left_value="188",
        right=RustConst("extract_motif.rs", "GC_LENGTH_BINS"),
        right_value="68",
        why=(
            "extract_motif.rs observes GC in GC_LENGTH_BINS (68) length bins, "
            "60-399bp, while gc_correction.rs declares 188 spanning 60-999bp. "
            "Every fragment of 395bp or more therefore collapses into the last "
            "bin (395-399bp) when GC observations are accumulated, while the "
            "expected counts (genome and targets) hold 397bp there and the "
            "correction model expects the full range. The ultra_long channel (401-1000bp) was added deliberately "
            "for necrosis detection, so this silently under-resolves exactly "
            "the fragments it was added to measure."
        ),
    ),
)

# Resolved, kept as a note rather than an entry:
#
# `fsc.channel_bounds` recorded that the gene/region aggregator split at
# <100/<150/<260/<400 while the genome-bin counter split at
# <=100/<=149/<=220/<=260/<=400 plus an ultra_long channel, so `mono_nucl`
# meant 150-220bp in FSC.parquet and 150-259bp in FSC.gene.parquet. Both paths
# now call `SizeChannel::of`, pinned by `fsc.channel_upper_bounds` above, and
# the divergence cannot recur without deleting that call.
