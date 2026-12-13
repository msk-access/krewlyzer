"""What a crash of the CLI prints (#110).

Sample folders are named for the patient (invariant #4), and a traceback that prints a frame's
local variables prints the paths they hold. Typer leaves them out by default only from 0.23.0, and
pyproject allows older releases, so the app leaves them out itself.
"""

import subprocess
import sys
import textwrap

from conftest import plain


def test_a_crash_prints_no_local_variables(tmp_path):
    script = tmp_path / "crash.py"
    script.write_text(textwrap.dedent("""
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
