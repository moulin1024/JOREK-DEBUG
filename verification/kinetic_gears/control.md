# Testing the source history in the ionisation pulse

A separate 1T build tests whether including the previous particle source is sufficient to restore the closed particle balance in [PART-047](../../particles_and_rng/PART-047_kinetic_gears_ionisation_balance.md). Use this diagnostic only with the [Gears pulse experiment](README.md). It assumes one neutral group, two empty initial steps, fixed geometry, one MPI rank and uninterrupted Gears evolution. It changes only density feedback and omits the restart and history handling a production implementation would need.

In a temporary 1T build insert this block in [`particles/kinetic_main.f90`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L405-L412) between the end of the inner particle loop and `! --- Update the fluid`. The accumulated rates already include division by the interval length. Thus $z=h_n/(h_n+h_{n-1})$ multiplies the previous **rate** directly. Multiplying the new rate by $h_n$ in the fluid step supplies the factor $h_n/h_{n-1}$ on the previous **count**.

```fortran
  ! Diagnostic control for the single-group Gears pulse only.
  block
    use coupling_variables, only: rho_idx_kin
    real*8, allocatable, save :: prev_rate(:,:,:,:)
    real*8, save :: prev_dt = 0.d0
    real*8 :: z
    associate(rate => jorek_feedback%rhs(:,:,:,:,rho_idx_kin))
      if (.not. allocated(prev_rate)) then
        allocate(prev_rate, mold=rate)
        prev_rate = 0.d0
      end if
      z = sim%tstep_fluid_si / (sim%tstep_fluid_si + prev_dt)
      block
        real*8, allocatable :: current(:,:,:,:)
        current = rate
        rate = (1.d0 + z)*current - z*prev_rate
        prev_rate = current
      end block
      prev_dt = sim%tstep_fluid_si
    end associate
  end block
```

Rebuild `kinetic_main` with `make -j5 kinetic_main` in that copy. From JOREK-DEBUG use the same tables as for the original runs.

```sh
python3 verification/kinetic_gears/pulse.py /path/to/1T-control /path/to/adf11 /tmp/pulse-control --history-control
```

This mode verifies the modified source and compares the cumulative ion gain with cumulative marker loss at every step. The [measured control](pulse_history_1T.csv) gives a gain of 1.0000000032 times the pulse on step 3. At step 14 the fractions are 0.9999999864, 1.0000000324 and 1.0000002282 for ratios 0.1, 1 and 2. In this experiment `projected_D` is the effective BDF2 source times the interval. Its negative value just after the pulse cancels the fluid history term. It does not represent a second physical reaction.
