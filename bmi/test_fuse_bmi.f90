program test_fuse_bmi
  use bmif_2_0_iso
  use fuse_bmi_module
  implicit none

  type(fuse_bmi) :: model
  integer :: s
  double precision :: current_time, end_time
  real, allocatable :: q_routed(:)
  integer :: grid_size
  character(len=512) :: config_file

  ! accept config file path from command line, or use default
  if (command_argument_count() >= 1) then
    call get_command_argument(1, config_file)
  else
    config_file = '/home/mandana/fuse/settings/fuse_bmi_config.txt'
  end if

  print *, '=== Initializing FUSE via BMI ==='
  print *, 'Config file: ', trim(config_file)
  s = model%initialize(trim(config_file))
  if (s /= BMI_SUCCESS) then
    print *, 'ERROR: initialize failed'
    stop 1
  end if

  s = model%get_start_time(current_time)
  s = model%get_end_time(end_time)
  print *, 'Start time (days):', current_time
  print *, 'End   time (days):', end_time

  s = model%get_grid_size(0, grid_size)
  allocate(q_routed(grid_size))

  print *, '=== Running update loop ==='
  s = model%get_current_time(current_time)
  do while (current_time < end_time)
    s = model%update()
    if (s /= BMI_SUCCESS) then
      print *, 'ERROR: update failed at day', current_time
      stop 1
    end if
    s = model%get_current_time(current_time)
    s = model%get_value('q_routed', q_routed)
    if (s == BMI_SUCCESS) then
      print *, 'Day', int(current_time), '| mean q_routed =', sum(q_routed)/size(q_routed)
    end if
  end do

  print *, '=== Finalizing ==='
  s = model%finalize()
  if (s /= BMI_SUCCESS) then
    print *, 'ERROR: finalize failed'
    stop 1
  end if

  deallocate(q_routed)
  print *, '=== Done ==='

end program test_fuse_bmi
