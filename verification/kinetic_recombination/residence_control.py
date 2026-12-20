"""Apply the constant-rate neutral residence integral to a disposable build."""
from pathlib import Path
import sys

source = Path(sys.argv[1]) / "particles/mod_particle_evolution.f90"
text = source.read_text()
needle = "ionize_prob = 1.d0 - exp(-ionize_rate * n_e * tstep_part_adj)"
assert text.count(needle) == 1
end = text.index("\n", text.index(needle))
extra = """
            ! Diagnostic control for frozen ionisation and excitation rates.
            if (ionize_rate * n_e * tstep_part_adj > 1.d-6) then
              line_rad_energy = line_rad_energy * ionize_prob / (ionize_rate * n_e * tstep_part_adj)
            else
              line_rad_energy = line_rad_energy * (1.d0 - 0.5d0 * ionize_rate * n_e * tstep_part_adj)
            endif
"""
source.write_text(text[:end] + extra + text[end:])
