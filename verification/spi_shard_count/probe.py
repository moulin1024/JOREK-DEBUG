"""Compile the species and radius calculation from the pinned JOREK source."""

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
  integer :: n_spi, i, i_p, trial
  integer, parameter :: i_inj=1, n_spi_begin=1, index_main_imp=1
  integer :: spi_abl_model(1)
  character(2) :: imp_type(1)
  character(4), parameter :: spi_shard_file(1) = ['none']
  real(8), parameter :: PI=acos(-1.d0), pellet_density=6.d8, pellet_density_bg=6.d8
  real(8) :: spi_quantity, spi_quantity_bg, mix_ratio, size_beta, N_shard_norm
  real(8) :: real_spi_quantity(2), spi_density_tmp, inventory, bg
  real(8), allocatable :: shard_size(:)
  logical :: ferr

  do trial=1,6
    n_spi=20
    spi_quantity=1.d19
    spi_quantity_bg=1.9d20
    imp_type='Ar'
    spi_abl_model=3
    select case(trial)
    case(2)
       spi_quantity=nearest(spi_quantity,1.d0)
    case(3)
       imp_type='Ne'
       spi_abl_model=2
    case(4)
       imp_type='Ne'
    case(5)
       n_spi=100
       spi_quantity_bg=9.9d20
    case(6)
       spi_quantity=1.d20
       spi_quantity_bg=1.9d21
    end select
    allocate(pellets(n_spi))
"""
    + block
    + """
    end if
    inventory=(4.d0*PI/3.d0)*6.d28*sum(pellets%spi_species*pellets%spi_radius**3)
    bg=(4.d0*PI/3.d0)*6.d28*sum((1.d0-pellets%spi_species)*pellets%spi_radius**3)
    write(*,'(a,i0,1x,a,2(1x,i0),4(1x,es24.16))') 'CASE ',trial,imp_type(1), &
      spi_abl_model(1),n_spi,n_spi*mix_ratio,sum(pellets%spi_species),inventory,bg
    deallocate(pellets)
  end do
end program
"""
)
with tempfile.TemporaryDirectory() as work:
    src = Path(work) / "probe.F90"
    exe = Path(work) / "probe"
    src.write_text(driver)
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
    print(
        "case,species,model,n_spi,n_spi_times_mix_ratio,sum_spi_species,impurity_atoms,D_atoms"
    )
    for line in lines:
        if line.startswith("CASE "):
            print(",".join(line.split()[1:]))
