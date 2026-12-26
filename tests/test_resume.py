"""An interrupted run resumes to the same final JSON as an uninterrupted run."""
import json

import pytest

import run_seed
from ally.instance import Config


def _strip(obj):
    obj = dict(obj)
    obj.pop("timing", None)
    return obj


def test_resume_gives_identical_json(tmp_path, tiny_cfg):
    cfg = Config(name="tiny", N=4, T=3, W=3, mip_gap=1e-7, time_limit=60.0,
                 grid=(0.5, 1.0, 2.0, 5.0), n_ctrl=20)
    a = tmp_path / "a"
    b = tmp_path / "b"
    fa = run_seed.run(cfg, 3, 4, a)
    with pytest.raises(run_seed.StopRun):
        run_seed.run(cfg, 3, 4, b, stop_after=2)
    assert (b / "seed_003.partial.json").exists()
    fb = run_seed.run(cfg, 3, 4, b)
    assert not (b / "seed_003.partial.json").exists()
    ja = _strip(json.loads(fa.read_text()))
    jb = _strip(json.loads(fb.read_text()))
    assert ja == jb
    # exit immediately when the final file exists
    assert run_seed.run(cfg, 3, 4, b) == fb
