! Controlled single-rank test with one N group and unchanged mesh.
block
  use hdf5
  use hdf5_io_module, only: HDF5_array4D_reading
  use coupling_variables, only: ics_indices_kin
  integer(HID_T) :: file
  integer :: ier, inode, iq
  logical :: restore_test
  real*8, allocatable :: prior(:,:,:,:)
  inquire(file='restore_imp_q',exist=restore_test)
  if (restore_test) then
    iq=ics_indices_kin(1)
    associate(nodes=>jorek_feedback%node_list)
      allocate(prior(nodes%n_nodes,n_tor,n_order+1,n_aux_var))
      prior=0.d0
      call h5open_f(ier)
      call h5fopen_f('jorek_restart.h5',H5F_ACC_RDONLY_F,file,ier)
      if (ier/=0) error stop 'opening restart'
      call HDF5_array4D_reading(file,prior,'aux_values')
      call h5fclose_f(file,ier)
      call h5close_f(ier)
      do inode=1,nodes%n_nodes
        nodes%node(inode)%values(:,:,iq)=prior(inode,:,:,iq)
      end do
      write(*,*) 'RESTORED_CHARGE',iq,maxval(prior(:,:,:,iq))
    end associate
  end if
end block
