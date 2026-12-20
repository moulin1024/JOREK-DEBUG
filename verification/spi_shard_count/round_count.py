"""Test whether rounding a nearly integral shard count restores Ar at fixed dose."""

import argparse
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("tree", type=Path, help="disposable JOREK build tree")
source = parser.parse_args().tree / "models/pellet_module.f90"
text = source.read_text()
old = "int(real(n_spi,8)*(mix_ratio))"
decl = "real*8  :: mix_ratio "
anchor = "\n      select case ( trim(imp_type(index_main_imp)) ) \n        case('D2')"
if text.count(decl) != 1 or text.count(old) != 2 or text.count(anchor) != 1:
    raise SystemExit("Expected the original JOREK shard calculation at 963d5790a.")
text = text.replace(decl, "real*8  :: shard_target\n    " + decl)
text = text.replace(
    anchor,
    """
      shard_target = real(n_spi,8) * mix_ratio
      if (abs(shard_target - anint(shard_target)) <= &
          8.d0 * epsilon(1.d0) * max(1.d0, abs(shard_target))) then
        shard_target = anint(shard_target)
      end if
"""
    + anchor,
)
source.write_text(text.replace(old, "int(shard_target)"))
