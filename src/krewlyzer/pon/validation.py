"""
PON Validation utilities.

Validates panel configuration between PON model and sample processing,
including on-target rate calculation and config compatibility checks.
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Optional, List
import logging

logger = logging.getLogger("pon.validation")


@dataclass
class ValidationResult:
    """Result of PON/panel validation."""

    valid: bool
    warnings: List[str]
    errors: List[str]

    def __bool__(self) -> bool:
        return self.valid


def validate_panel_config(
    pon_model,
    target_regions: Optional[Path] = None,
    assay: Optional[str] = None,
) -> ValidationResult:
    """
    Validate panel configuration between PON and sample processing.

    Checks for mismatches that could cause incorrect normalization:
    - PON built in panel mode but sample processed without --target-regions
    - PON built in WGS mode but sample processed with --target-regions
    - Assay mismatch (PON assay != sample assay)

    Args:
        pon_model: Loaded PonModel instance
        target_regions: Path to target regions BED (None = WGS mode)
        assay: Sample assay code (xs1, xs2, etc.)

    Returns:
        ValidationResult with warnings and errors
    """
    warnings = []
    errors = []

    sample_panel_mode = target_regions is not None
    pon_panel_mode = getattr(pon_model, "panel_mode", False)
    pon_assay = getattr(pon_model, "assay", "")

    # Check panel mode mismatch
    if pon_panel_mode and not sample_panel_mode:
        warnings.append(
            "PON was built in panel mode but sample is processed without --target-regions. "
            "GC correction may be suboptimal."
        )

    if not pon_panel_mode and sample_panel_mode:
        warnings.append(
            "PON was built in WGS mode but sample has --target-regions. "
            "On-target GC correction not available from this PON."
        )

    # Check assay mismatch
    if assay and pon_assay and assay.lower() != pon_assay.lower():
        errors.append(
            f"Assay mismatch: sample assay '{assay}' != PON assay '{pon_assay}'. "
            f"Use a PON built for the same assay."
        )

    # Check for missing on-target baselines
    if sample_panel_mode and pon_panel_mode:
        if (
            not hasattr(pon_model, "gc_bias_ontarget")
            or pon_model.gc_bias_ontarget is None
        ):
            warnings.append(
                "PON panel mode is set but gc_bias_ontarget is missing. "
                "On-target GC correction will use off-target baseline."
            )

    valid = len(errors) == 0

    return ValidationResult(valid=valid, warnings=warnings, errors=errors)


def validate_skip_pon(
    skip_pon: bool,
    pon_model: Optional[Path],
) -> ValidationResult:
    """
    Validate --skip-pon and -P/--pon-model mutual exclusivity.

    Args:
        skip_pon: True if --skip-pon flag was provided
        pon_model: Path to PON model if -P/--pon-model was provided

    Returns:
        ValidationResult with error if both flags are provided
    """
    # Type annotations required: mypy cannot infer type from empty list/empty dict literals.
    warnings: List[str] = []
    errors: List[str] = []

    if skip_pon and pon_model is not None:
        errors.append(
            "--skip-pon and -P/--pon-model are mutually exclusive. "
            "Use --skip-pon for raw output, or -P for z-score normalization, but not both."
        )

    valid = len(errors) == 0

    return ValidationResult(valid=valid, warnings=warnings, errors=errors)


def print_validation_warnings(result: ValidationResult, console=None):
    """
    Print validation warnings/errors to console.

    Args:
        result: ValidationResult from validate_panel_config()
        console: Optional Rich Console for formatted output
    """
    if console is None:
        from rich.console import Console

        console = Console(stderr=True)

    for error in result.errors:
        console.print(f"[bold red]❌ ERROR:[/bold red] {error}")

    for warning in result.warnings:
        console.print(f"[yellow]⚠️  WARNING:[/yellow] {warning}")
