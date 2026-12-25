import os
import subprocess
import sys

import pytest

NAMES = ["Esp\u00e8ce_\u00c1", "\u0141\u00f3d\u017a_1", "plain"]


@pytest.mark.parametrize("output_format", ["fasta", "clustal"])
def test_non_ascii_names_do_not_depend_on_default_encoding(tmp_path, output_format):
    in_file = tmp_path / "in.fa"
    out_file = tmp_path / "out"
    in_file.write_text(
        "".join(f">{name}\nACGTACGT\n" for name in NAMES), encoding="utf-8"
    )

    # Run without UTF-8 as the default encoding, as is usual on Windows.
    env = {**os.environ, "LC_ALL": "C", "PYTHONCOERCECLOCALE": "0", "PYTHONUTF8": "0"}
    result = subprocess.run(
        [sys.executable, "-m", "clipkit", str(in_file), "-o", str(out_file)]
        + ["-m", "gappy", "-of", output_format, "-q"],
        env=env,
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stdout + result.stderr
    output = out_file.read_text(encoding="utf-8")
    assert all(name in output for name in NAMES)
