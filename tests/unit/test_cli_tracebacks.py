"""What the CLI writes to a stderr that is not a terminal (#110): a crash, and its log.

Sample folders are named for the patient (invariant #4), and a traceback that prints a frame's
local variables prints the paths they hold. Typer leaves them out by default only from 0.23.0, and
pyproject allows older releases, so the app leaves them out itself.

Each test runs the CLI in a process of its own: inside pytest the root logger already has pytest's
handlers, so the CLI's own is never installed.
"""

import json
import shlex
import subprocess
import sys
import textwrap

from conftest import plain


def test_a_crash_prints_no_local_variables(tmp_path):
    """Typer is first made to show local variables by default, as every release before 0.23.0
    does, so only the app's own setting leaves them out: the test fails without it on any Typer.
    With the Typer CI installs it passed with the setting deleted, which leaves an environment
    with an older Typer, one not reinstalled since, printing them."""
    script = tmp_path / "crash.py"
    script.write_text(textwrap.dedent("""
            import typer

            _init = typer.Typer.__init__

            def _showing_locals_by_default(self, *args, **kwargs):
                kwargs.setdefault("pretty_exceptions_show_locals", True)
                _init(self, *args, **kwargs)

            typer.Typer.__init__ = _showing_locals_by_default

            from krewlyzer.cli import app

            @app.command("crash-for-test")
            def crash_for_test():
                # Built at run time: Rich prints the source lines around the frame.
                secret = "SENTINEL" + "-LOCAL"
                raise ValueError("boom")

            app(["crash-for-test"])
            """))

    proc = subprocess.run([sys.executable, str(script)], capture_output=True, text=True)

    out = plain(proc.stdout + proc.stderr)
    assert proc.returncode == 1, out
    assert "ValueError" in out, out
    assert "SENTINEL-LOCAL" not in out, out


def test_a_log_written_to_a_file_keeps_each_line_whole(tmp_path):
    """In a file, a SLURM or Nextflow log, each line of a record is written whole: the command
    `build-pon` prints to rebuild a PON can be pasted, and a grep finds a whole warning. Rich laid
    each record out at 80 columns, splitting both over several lines."""
    command = [
        "krewlyzer",
        "build-pon",
        "--from-outputs",
        str(tmp_path / "kept cache"),
        "-o",
        str(tmp_path / "rebuilt.pon.parquet"),
        "--cohort-label",
        "a-cohort",
        "--allow-failures",
    ]
    warning = (
        "  donor4: left out of breakpoint_motif_baseline: motif failed (OSError); "
        "donor4.BreakPointMotif.parquet is another run's and was not read"
    )
    script = tmp_path / "log.py"
    script.write_text(textwrap.dedent("""
            import json, logging, shlex, sys
            from krewlyzer.cli import app

            command, warning = json.loads(sys.argv[1]), sys.argv[2]

            @app.command("log-for-test")
            def log_for_test():
                log = logging.getLogger("build-pon")
                log.info("  Rebuild from them (4 of 5 donors):\\n    " + shlex.join(command))
                log.warning(warning)

            app(["log-for-test"])
            """))

    proc = subprocess.run(
        [sys.executable, str(script), json.dumps(command), warning],
        capture_output=True,
        text=True,
    )

    assert proc.returncode == 0, proc.stderr
    lines = proc.stderr.splitlines()
    header = next(i for i, line in enumerate(lines) if "Rebuild from them" in line)
    assert shlex.split(lines[header + 1]) == command, proc.stderr
    assert [line for line in lines if line.endswith(warning)], proc.stderr
