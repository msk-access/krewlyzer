"""Rendering for contract-gate results: a table to read, JSON to track."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional

from rich.console import Console
from rich.table import Table

from .findings import Category, Finding, Severity
from .gate import Result

_STYLE = {
    Severity.ERROR: "red",
    Severity.WARN: "yellow",
    Severity.SKIP: "dim",
}

_ORDER = {Severity.ERROR: 0, Severity.WARN: 1, Severity.SKIP: 2}


def _sorted(findings: List[Finding]) -> List[Finding]:
    return sorted(findings, key=lambda f: (_ORDER[f.severity], f.table or "", f.id))


#: Shown when a run has degeneracy errors, unless the caller supplies its own.
#:
#: The two gates have different remedies -- an output column can be declared
#: `vary=NEVER` with a written reason, a PON block cannot -- and offering the
#: wrong one is worse than offering none.
DEFAULT_DEGENERACY_NOTE = (
    "a constant column passes every schema check and still reaches a model "
    "fit. Fix the metric, or declare it vary=NEVER with a written reason -- "
    "do not silence the check."
)

PON_DEGENERACY_NOTE = (
    "a baseline that cannot vary with its cohort was not fitted to one. There "
    "is no way to declare this expected -- rebuild the PON with build-pon, and "
    "check the builder is reading the columns it thinks it is."
)


def render(
    result: Result,
    console: Console,
    degeneracy_note: str = DEFAULT_DEGENERACY_NOTE,
    unit: str = "sample",
    n_checked: Optional[int] = None,
) -> None:
    """Print the findings table.

    `unit` and `n_checked` exist because this renders for two gates that count
    different things. `validate-output` fills `result.samples`; `validate-pon`
    checks models and leaves it empty, so it read "0 sample(s) · contract
    satisfied" after checking four -- a summary line saying nothing was
    inspected above a line saying it passed.
    """
    counts = result.counts()
    total = len(result.samples) if n_checked is None else n_checked
    console.print(
        f"\n[bold]{total} {unit}(s)[/bold] · "
        f"[red]{counts['error']} error[/red] · "
        f"[yellow]{counts['warn']} warning[/yellow] · "
        f"[dim]{counts['skip']} skipped[/dim]"
    )

    if not result.findings:
        console.print("[green]contract satisfied[/green]")
        return

    table = Table(show_lines=False, header_style="bold")
    table.add_column("severity", width=8)
    table.add_column("category", width=11)
    table.add_column("table", width=30, overflow="fold")
    table.add_column("finding", overflow="fold")

    for f in _sorted(result.findings):
        n = len(f.samples)
        scope = f" [dim]({n} sample{'s' if n != 1 else ''})[/dim]" if n else ""
        table.add_row(
            f"[{_STYLE[f.severity]}]{f.severity.value}[/{_STYLE[f.severity]}]",
            f.category.value,
            (f.table or "").lstrip("."),
            f.message + scope,
        )
    console.print(table)

    degenerate = [
        f
        for f in result.findings
        if f.category is Category.DEGENERACY and f.severity is Severity.ERROR
    ]
    if degenerate:
        console.print(f"\n[bold]Note:[/bold] {degeneracy_note}")


def to_json(
    result: Result,
    path: Path,
    version: str,
    *,
    unit: str = "sample",
    checked: Optional[List[str]] = None,
) -> None:
    """Write the report as JSON, with what it checked as ``n_{unit}s`` and ``{unit}s``:
    ``checked``, or by default ``result.samples``.

    As for `render`: `validate-pon` checks models, and its report said ``n_samples: 0`` of
    every PON it checked (#99).
    """
    names = result.samples if checked is None else checked
    payload: Dict[str, Any] = {
        "schema_version": "1",
        "krewlyzer_version": version,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        f"n_{unit}s": len(names),
        f"{unit}s": names,
        "summary": result.counts(),
        "exit_code": result.exit_code,
        "findings": [f.to_dict() for f in _sorted(result.findings)],
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2))


#: How much of a report ``warning_lines`` prints. A 16,000-sample cohort can miss hundreds of
#: samples, and a broken build can make one degeneracy finding per column; the report holds
#: them all, and the lines are for a console.
MAX_FINDINGS_PRINTED = 10
MAX_SAMPLES_PRINTED = 5


def warning_lines(result: Result) -> List[str]:
    """The report's ERROR and WARN findings as a few lines a console can show.

    The pipeline's cohort step only reports, so its findings reach a person only if they are
    printed; it prints these, one WARN each. They are made here rather than in the workflow,
    where an exception while parsing JSON would end the run. SKIP ("could not be judged") is
    left to the report. Nothing to print gives no lines, not a line of zero counts.
    """
    shown = [f for f in _sorted(result.findings) if f.severity is not Severity.SKIP]
    if not shown:
        return []

    lines = []
    for finding in shown[:MAX_FINDINGS_PRINTED]:
        line = f"{finding.severity.value.upper()} {finding.id}: " + " ".join(
            finding.message.split()
        )
        if finding.samples:
            names = ", ".join(finding.samples[:MAX_SAMPLES_PRINTED])
            more = len(finding.samples) - MAX_SAMPLES_PRINTED
            line += f" ({names}, and {more} more)" if more > 0 else f" ({names})"
        lines.append(line)
    if len(shown) > MAX_FINDINGS_PRINTED:
        lines.append(
            f"... and {len(shown) - MAX_FINDINGS_PRINTED} more finding(s); "
            "every one is in the report"
        )
    counts = result.counts()
    lines.append(
        f"{counts[Severity.ERROR.value]} error(s), {counts[Severity.WARN.value]} "
        f"warning(s) across {len(result.samples)} sample(s)"
    )
    return lines
