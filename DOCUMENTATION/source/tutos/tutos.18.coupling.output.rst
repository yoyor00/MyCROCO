Outputs, logs
=============

Once your job is launched, two directories should appear:

* ``${CHOME}/jobs_${CEXPER}``
* ``${CWORK}/rundir``

``${CHOME}``, ``${CWORK}`` being variables you specified in 
``myenv_mypath.sh``. 
The first is where jobs and logs are put. The second is where 
your job is running and where outputs/restarts are stored:

* ``${CEXPER}_execute``: running directory, where you can find all the files 
  used to run your simulation
* ``${CEXPER}_outputs``: output directory, where you should find the output of 
  the different models if the run was successful
* ``${CEXPER}_restarts``: restart directory, where you should find the restart 
  files, which are used for the next job if ``RESTART_FLAG`` is set to ``TRUE``. 

In these directories, you will find one folder per job. 
This means that if the simulation is 12 jobs long, you will have 12 folders named with 
the dates of each job.

If an error occurs during your job, check the log files in 
``${CHOME}/jobs_${CEXPER}`` for the job log, 
or in ``${CWORK}/rundir/${CEXPER}_execute`` for the model and OASIS logs:

* ``out_run.txt``: general log
* ``rsl.error.0000 rsl.out.0000 rsl.error.000* rsl.out.000*``: WRF logs
* ``croco.log``: CROCO log
* ``grid.out  ounf.out  prnc.wind.out strt.out log.ww3``: WW3 logs
* ``nout.000000 debug.root.01 debug.root.02``: OASIS logs

Typical issues you may encounter are:

* Files not found: check your file names and paths, and check ``myenv_mypath.sh`` 
  and ``mynamelist.sh``.
* Inconsistency in exchanged variables: check the OASIS ``namcouple`` file, especially 
  the variable names.
* Inconsistent dimensions of the grids in the different files: check the model 
  grid files, the OASIS grid and mask files, the OASIS remapping weight files, 
  as well as the model and OASIS namelists. Note: OASIS grid, mask, and rmp* 
  files are not recomputed if they already exist in your directory (make sure 
  to clean them in case of error).
* Model blow-up: check the model log files. If the blow-up is due to a CFL issue 
  (unrealistic speed) or a segmentation fault, decrease the model time step in 
  ``mynamelist.sh``, but be careful to keep consistency between the coupling 
  time step and the model time steps (they should be multiples of each other).

