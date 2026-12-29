"""
PON Validation utilities.

Warns of a panel PON without its on-target GC baseline, and checks `--skip-pon` with `-P`.
A PON built for another assay or on other targets than the run's is refused where it is
loaded (`core.pon_integration.load_pon_model`), before this.
"""

from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Optional, List
import logging

if TYPE_CHECKING:
    from krewlyzer._core import Targets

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
    targets: Optional["Targets"] = None,
) -> ValidationResult:
    """
    Warn of a panel PON without its on-target GC baseline.

    Warnings only, which run-all prints. A PON built for another assay is refused where
    it is loaded (`core.pon_integration.load_pon_model`), and one built on other targets
    than the run's, a WGS PON for a panel run or the reverse included, by
    `refuse_other_targets`, so neither reaches here.

    Args:
        pon_model: Loaded PonModel instance
        targets: The run's targets (None = WGS mode)

    Returns:
        ValidationResult with warnings and no errors
    """
    warnings: List[str] = []

    sample_panel_mode = targets is not None
    pon_panel_mode = getattr(pon_model, "panel_mode", False)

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

    return ValidationResult(valid=True, warnings=warnings, errors=[])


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
