******************************************
Overlapping Schwarz (OLS) latency hiding
******************************************

For MPI builds, CROCO can hide the latency of 2-D barotropic halo
exchanges with an Overlapping Schwarz (OLS) method. Instead of exchanging
the halo at every barotropic step, OLS exchanges extra halo layers once per
block of barotropic steps and computes redundantly in the overlap region
between neighbouring MPI tiles. For a given MPI decomposition the results
are bit-identical to the plain scheme.

.. _parallel_ols:

Method
######

Each MPI tile computes its interior ``Istr..Iend`` plus an extended halo
``IstrO..IendO`` that overlaps the neighbouring tile by ``ols_2d_add_layers``
cells. The extended halo is refreshed at the beginning of a block of
``ols_2d_comm_n_times`` barotropic steps; between two exchanges the computed
halo shrinks by ``ols_2d_ts_halo_reduction`` layers per step.

.. figure:: figures/parallel/parallel_ols_overlap.png
   :scale: 75 %

   Extended halo exchanged by OLS between two neighbouring MPI tiles.

.. figure:: figures/parallel/parallel_ols_timeline.png
   :scale: 75 %

   OLS block of barotropic steps: one extended exchange, then shrinking
   halo computation without MPI exchange.

.. figure:: figures/parallel/parallel_ols_valid_layers.png
   :scale: 75 %

   Number of valid extra halo layers over two exchange blocks
   (``ADD_LAYERS=4``, ``COMM_N_TIMES=4``, ``TS_HALO_REDUCTION=1``).

At step ``p`` of a block, the number of extra layers still computed is:

.. math::

   \mathrm{ADD\_AUX}(p) = \mathrm{ols\_2d\_add\_layers}
   - \mathrm{ols\_2d\_ts\_halo\_reduction} \, p

The parameters must satisfy:

.. math::

   \mathrm{ols\_2d\_add\_layers} \ge
   \mathrm{ols\_2d\_ts\_halo\_reduction}
   (\mathrm{ols\_2d\_comm\_n\_times} - 1) + 1

Base ghost layers
#################

The OLS exchange communicates ``max(ols_2d_add_layers +
OLS_2D_EXCHANGE_BASE, OLS_BASE_GHOST_LAYERS)`` layers, where
``OLS_2D_EXCHANGE_BASE`` is 2 for the standard schemes and 3 for the 2-D
UP3 momentum advection scheme (``M2_HADV_UP3``). ``OLS_BASE_GHOST_LAYERS``
is 2 for the standard schemes and 3 when ``THREE_GHOST_POINTS`` is set by a
high-order option (``TS_HADV_UP5``, ``TS_HADV_C6``, ``TS_HADV_WENO5``,
``BIO_HADV_WENO5``, ``BEDLOAD_UP5``, ``BEDLOAD_WENO5``, ``UV_HADV_UP5``,
``UV_HADV_C6``, ``UV_HADV_WENO5``, ``W_HADV_WENO5``, ``W_HADV_UP5``,
``W_HADV_C6``) or for 2-D ``M2_HADV_UP3`` OLS builds. The array dimensions
and MPI buffers use ``OLS_MAX_BASE_GHOST_LAYERS`` (at least 3) plus
``MPI_OLS_2D_MAX_ADD_LAYERS``, so OLS capacity is added on top of the
active base ghost width.

With ``M2_HADV_UP3`` the UP3 advection stencil reads the preliminary
fluxes ``urhs``, ``vrhs``, ``DUon`` and ``DVom`` two layers beyond
``IstrO..JendO``. Under OLS these fluxes are recomputed locally each
barotropic step instead of being exchanged, which requires one extra layer
of the old barotropic state (3 layers beyond ``IstrO``/``JstrO``). This is
provided by the base-3 OLS exchange and, between exchanges, by requiring
``ols_2d_ts_halo_reduction >= 2`` when ``ols_2d_comm_n_times > 1``.

Configuration
#############

OLS requires an MPI build with the compile-time capacity key (integer,
default ``0`` = disabled)::

   # define MPI_OLS_2D_MAX_ADD_LAYERS 8

The runtime parameters are set in the optional ``&croco_ols`` namelist
section (see :ref:`namelist-ols`)::

   &croco_ols
     lols_2d = .true.
     ols_2d_add_layers = 4
     ols_2d_comm_n_times = 4
     ols_2d_ts_halo_reduction = 1
   /

``ols_2d_add_layers`` must satisfy
``1 <= ols_2d_add_layers <= MPI_OLS_2D_MAX_ADD_LAYERS``. The 2-D
``M2_HADV_UP3`` momentum advection scheme is supported (in non-``SOLVE3D``
builds) provided ``ols_2d_ts_halo_reduction >= 2`` when
``ols_2d_comm_n_times > 1``. OLS is not supported with ``AGRIF``; the
OpenACC variants are not part of the validated OLS configuration. The
former CPP keys ``MPI_OLS_2D``, ``MPI_OLS_2D_ADD_LAYERS``,
``MPI_OLS_2D_COMM_N_TIMES`` and ``MPI_OLS_2D_TS_HALO_REDUCTION`` are
replaced by this namelist section.
