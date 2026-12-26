import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import pytest  # noqa: E402

from ally.instance import Config  # noqa: E402


@pytest.fixture
def tiny_cfg():
    return Config(name="tiny", N=4, T=3, W=3, mip_gap=1e-7, time_limit=60.0,
                  grid=(0.5, 1.0, 2.0, 5.0), n_ctrl=50)


@pytest.fixture
def tiny5_cfg():
    return Config(name="tiny5", N=5, T=3, W=3, mip_gap=1e-7, time_limit=60.0,
                  grid=(0.5, 1.0, 2.0, 5.0), n_ctrl=50)
