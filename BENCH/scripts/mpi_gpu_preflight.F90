!======================================================================
! MPI + OpenACC preflight for the GPU CI jobs.
!
! What it checks, on every rank, before the benchmark spends its build and
! run time:
!   * an NVIDIA OpenACC device exists and is actually selected (not the
!     host fallback, which would make a "GPU" run silently use the CPU);
!   * a device buffer can be handed to MPI through '!$acc host_data
!     use_device' and arrives intact, i.e. the MPI is GPU-aware.
!
! The second point is the reason this program exists.  The halo exchanges
! ('OCEAN/MessPass2D.F', 'MessPass3D.F') pass device pointers straight to
! MPI; with a non-CUDA-aware MPI that does not fail loudly, it transfers
! the wrong bytes and the model silently produces wrong halo values.  The
! symptom is then an unexplained CPU/GPU mismatch in the comparison, which
! is exactly the failure this job is meant to report.  Failing here instead
! makes it attributable to the runner.
!
! Where it is used: the 'nvfortran_mpi_gpu' job in '.gitlab-ci.yml' builds
! it with 'mpif90 -acc=gpu' and runs it with 'mpirun -np $RANKS' before
! calling 'bench-croco.py' and 'BENCH/scripts/assert_mpi_gpu_coverage.py'.
! It is a CI probe, not part of the model build; nothing in CROCO itself
! references it.  A failure aborts the job through 'MPI_Abort'.
!======================================================================
program mpi_gpu_preflight
  use mpi
  use openacc
  implicit none
  integer, parameter :: n = 16
  integer :: ierr, rank, nranks, ndevices, device, i, source, dest, errors, all_errors
  integer :: status(MPI_STATUS_SIZE)
  real(kind=8) :: sendbuf(n), recvbuf(n)

  call MPI_Init(ierr)
  if (ierr /= MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD, ierr, ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, nranks, ierr)
  ! Require a real NVIDIA accelerator on every rank, not the OpenACC host.
  ndevices = acc_get_num_devices(acc_device_nvidia)
  if (ndevices < 1) then
    write(*,*) 'ERROR: rank', rank, 'has no NVIDIA OpenACC device'
    call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
  endif
  device = mod(rank, ndevices)
  call acc_set_device_num(device, acc_device_nvidia)
  if (acc_get_device_type() /= acc_device_nvidia) then
    write(*,*) 'ERROR: rank', rank, 'did not select an NVIDIA OpenACC device'
    call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
  endif
  write(*,*) 'rank', rank, 'NVIDIA devices', ndevices, 'selected device', &
             acc_get_device_num(acc_device_nvidia)

  ! Use the same device-buffer MPI transfer pattern as the halo routines.
  !$acc enter data create(sendbuf, recvbuf)
  !$acc parallel loop present(sendbuf)
  do i = 1, n
    sendbuf(i) = rank * 1000 + i
  enddo
  !$acc end parallel loop
  source = mod(rank - 1 + nranks, nranks)
  dest = mod(rank + 1, nranks)
  !$acc host_data use_device(sendbuf, recvbuf)
  call MPI_Sendrecv(sendbuf, n, MPI_DOUBLE_PRECISION, dest, 42, &
                    recvbuf, n, MPI_DOUBLE_PRECISION, source, 42, &
                    MPI_COMM_WORLD, status, ierr)
  !$acc end host_data
  if (ierr /= MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD, ierr, ierr)
  !$acc update self(recvbuf)
  errors = 0
  do i = 1, n
    if (recvbuf(i) /= source * 1000 + i) errors = errors + 1
  enddo
  !$acc exit data delete(sendbuf, recvbuf)
  call MPI_Allreduce(errors, all_errors, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
  if (all_errors /= 0) then
    write(*,*) 'ERROR: wrong device-buffer MPI results:', all_errors
    call MPI_Abort(MPI_COMM_WORLD, 2, ierr)
  endif
  if (rank == 0) write(*,*) 'GPU-aware MPI device-buffer transfer passed'
  call MPI_Finalize(ierr)
end program mpi_gpu_preflight
