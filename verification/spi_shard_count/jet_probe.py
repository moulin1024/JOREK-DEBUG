"""Test the nominal JET atom totals under several possible injection settings.

Table 1 of Stein-Lubrano et al. (2024), DOI 10.1088/1741-4326/ad1d10,
lists experimental inventories. The authors vary the number of shards in
section 7. These tests use equal radii to isolate the species assignment.
The densities, ablation models and radii are controls. The original JOREK
inputs would be needed to establish the settings in the published runs.
"""

import csv
from fractions import Fraction
from math import isclose
from pathlib import Path
import subprocess
import sys
import tempfile


source = (Path(sys.argv[1]) / "models" / "pellet_module.f90").read_text().splitlines()
block = "\n".join(source[695:816])
assert block.startswith("    if (n_spi >= 1) then")
assert "real_spi_quantity(1) / size_beta**3" in block
assert block.rstrip().endswith("end do")
driver = (
    """
program spi_check
  implicit none
  type shard
    real(8) :: spi_species, spi_radius
  end type
  type(shard), allocatable :: pellets(:)
  integer :: n_spi, i, i_p, trial, setting
  integer, parameter :: i_inj=1, n_spi_begin=1, index_main_imp=1
  integer :: spi_abl_model(1)
  character(2) :: imp_type(1)
  character(4), parameter :: spi_shard_file(1) = ['none']
  real(8), parameter :: PI=acos(-1.d0)
  real(8) :: pellet_density, pellet_density_bg
  real(8) :: spi_quantity, spi_quantity_bg, mix_ratio, size_beta, N_shard_norm
  real(8) :: real_spi_quantity(2), spi_density_tmp
  real(8), allocatable :: shard_size(:)
  logical :: ferr

  do trial=1,8
    n_spi=merge(111,32,mod(trial,2)==1)
    spi_quantity=2.46d22
    spi_quantity_bg=5.74d21
    imp_type='Ne'
    spi_abl_model=2
    pellet_density=5.985d8
    pellet_density_bg=5.958d8
    setting=(trial+1)/2
    select case(setting)
    case(2)
       pellet_density=pellet_density_bg
    case(3)
       pellet_density=6.d8
       pellet_density_bg=6.d8
    case(4)
       pellet_density=pellet_density_bg
       spi_abl_model=3
    end select
    allocate(pellets(n_spi))
"""
    + block
    + """
    end if
    write(*,'(a,i0,1x,a,2(1x,i0),6(1x,es24.16))') 'CASE ',trial,imp_type(1), &
      spi_abl_model(1),n_spi,pellet_density,pellet_density_bg,n_spi*mix_ratio, &
      real(count(pellets%spi_species>0.d0),8),real_spi_quantity(2),real_spi_quantity(1)
    deallocate(pellets)
  end do
end program
"""
)
# Compare the unmodified initializer and a control at the identical input.
# The tolerance is the same as in round_count.py. No source file is modified.
old = "int(real(n_spi,8)*(mix_ratio))"
assert block.count(old) == 2
target = "real(n_spi,8)*mix_ratio"
rounded = (f"int(merge(anint({target}), {target}, abs({target}-anint({target}))"
           f" <= 8.d0*epsilon(1.d0)*max(1.d0,abs({target}))))")


def measure(code):
    with tempfile.TemporaryDirectory() as work:
        src = Path(work) / "probe.F90"
        exe = Path(work) / "probe"
        src.write_text(code)
        subprocess.run(
            [
                "gfortran",
                "-O2",
                "-fdefault-real-8",
                "-fdefault-double-8",
                "-DWITH_Impurities",
                "-ffree-line-length-none",
                "-fcheck=all",
                str(src),
                "-o",
                str(exe),
            ],
            check=True,
        )
        lines = subprocess.check_output([exe], text=True).splitlines()
    return [line.split()[1:] for line in lines if line.startswith("CASE ")]


original = measure(driver)
control = measure(driver.replace(old, rounded))
assert len(original) == len(control) == 8
output = csv.writer(sys.stdout, lineterminator="\n")
output.writerow(["case", "model", "n_spi", "pellet_density", "pellet_density_bg",
                 "exact_volume_target", "binary64_volume_target", "shards_with_neon",
                 "Ne_atoms", "D_atoms", "control_shards_with_neon", "control_Ne_atoms",
                 "control_D_atoms"])
for row, fixed in zip(original, control):
    assert row[:7] == fixed[:7]
    trial, species, model, number, density, background, computed = row[:7]
    # The two printed atom counts are in the exact ratio 30 to 7.
    ne, d = int(float(density)), int(float(background))
    exact = Fraction(int(number) * 30 * d, 30 * d + 7 * ne)
    for result in (row, fixed):
        assert isclose(float(result[8]) + float(result[9]), 3.034e22, rel_tol=1e-12)
    if model == "3":
        assert row == fixed and isclose(float(row[8]), 2.46e22, rel_tol=1e-12)
        assert int(float(row[7])) == int(number)
    else:
        assert int(float(row[7])) == int(float(computed))
        assert int(float(fixed[7])) == int(exact)
    output.writerow([trial, model, number, ne, d, exact, computed, int(float(row[7])),
                     *row[8:], int(float(fixed[7])), *fixed[8:]])
