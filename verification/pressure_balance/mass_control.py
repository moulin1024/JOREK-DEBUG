"""Diagnostic replacement valid only for the uniform cold-source experiment."""
import sys
from pathlib import Path
src = Path(sys.argv[1]) / "models/model600/mod_elt_matrix_fft.f90"
lines = src.read_text().splitlines(keepends=True)
for line, name in [(3389, 'Ti'), (3758, 'Te'), (4202, 'T')]:
    a = lines[line - 1]
    assert f'amat(var_{name},var_{name}) = v * (r0_corr +' in a
    lines[line - 1] = a.replace('r0_corr +', 'r0_corr + tstep*particle_source(ms,mt) +')
src.write_text("".join(lines))
