"""The standalone benchmark script must report a sane screening efficiency."""

import importlib.util
import re
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "benchmarks" / "run_benchmarks.py"


def test_benchmark_script_reports_efficiency_as_a_percentage(capsys) -> None:
    spec = importlib.util.spec_from_file_location("run_benchmarks", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    module.benchmark_roundtrip()

    match = re.search(r"Efficiency: ([0-9.]+)%", capsys.readouterr().out)
    assert match is not None
    assert 0.0 < float(match.group(1)) <= 100.0
