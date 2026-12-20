"""Apply the PART-049 position control to a disposable JOREK build tree."""

from pathlib import Path
import argparse

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("tree", type=Path)
path = parser.parse_args().tree / "particles/mod_particle_wall_interaction.f90"
text = path.read_text()
old = """      if (.not. inside_polygon(size(this%poly_R),this%poly_R,this%poly_Z,pa(j)%x(1),pa(j)%x(2))) then !if particle not inside polygon, don't do the action
        cycle
      end if"""
new = """      block
        real*8 :: R_hit, Z_hit
        call interp_RZ(sim%fields%node_list,sim%fields%element_list,-pa(j)%i_elm, &
                       pa(j)%st(1),pa(j)%st(2),R_hit,Z_hit)
        if (.not. inside_polygon(size(this%poly_R),this%poly_R,this%poly_Z,R_hit,Z_hit)) cycle
      end block"""
if text.count(old) != 1:
    raise SystemExit("Expected the original JOREK part2self_action at 963d5790a.")
path.write_text(text.replace(old, new))
