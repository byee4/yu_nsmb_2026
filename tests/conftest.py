"""Load documented analysis helpers against synthetic local fixtures."""
import importlib.util
from pathlib import Path

import pytest


@pytest.fixture
def analysis_module():
    def load(relative):
        path = Path(__file__).resolve().parents[1] / relative
        spec = importlib.util.spec_from_file_location('analysis_helpers', path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    return load
