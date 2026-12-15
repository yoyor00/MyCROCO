.. _testcasesreview:

********************
Review of test cases
********************

List of the available test cases :

- ``ACOUSTIC`` — :ref:`Acoustic wave <testcase_acoustic>`
- ``BASIN`` — :ref:`Basin <testcase_basin>`
- ``CANYON``, ``CANYON_STRAT`` — :ref:`Canyon <testcase_canyon>`
- ``EQUATOR`` — :ref:`Equator <testcase_equator>`
- ``GRAV_ADJ`` — :ref:`Gravitational Adjustment <testcase_grav_adj>`
- ``IGW`` — :ref:`Internal Tide (COMODO) <testcase_igw>`
- ``INNERSHELF``, ``INNERSHELF_EKMAN`` — :ref:`Inner Shelf <testcase_innershelf>`
- ``INTERNAL`` — :ref:`Internal Tide <testcase_internal>`
- ``ISOLITON`` — :ref:`Internal Soliton <testcase_isoliton>`
- ``ANA_JET`` — :ref:`Baroclinic Jet <testcase_jet>`
- ``KH_INST``, ``KH_INST3D``, ``KH_INSTY`` — :ref:`Kelvin-Helmholtz Instability <testcase_kh_inst>`
- ``KILPATRICK`` — :ref:`Kilpatrick <testcase_kilpatrick>`
- ``MOVING_BATHY`` — no dedicated page yet
- ``OVERFLOW`` — :ref:`Gravitational/Overflow <testcase_overflow>`
- ``SANDBAR``, ``SANDBAR_OFFSHORE``, ``SANDBAR_ONSHORE`` — :ref:`Sandbar <sandbar>`
- ``SEAMOUNT`` — :ref:`Seamount <testcase_seamount>`
- ``SHELFRONT`` — :ref:`Shelf front <testcase_shelfront>`
- ``SHOREFACE`` — :ref:`Planar Beach <shoreface>`
- ``SOLITON`` — :ref:`Equatorial Rossby Wave <testcase_soliton>`
- ``SWASH`` — :ref:`Swash <swash>`
- ``TANK``, ``TANKY`` — :ref:`Tank <testcase_tank>`
- ``THACKER``, ``THACKER_2DV`` — :ref:`Thacker <testcase_thacker>`
- ``TIDAL_FLAT`` — :ref:`Sediment test cases <sediment>`
- ``TS_HADV_TEST``, ``TS_HADV_TEST_DIAG``, ``TS_HADV_TEST_ROT``, 
  ``TS_HADV_TEST_PER`` — :ref:`Horizontal tracer advection <testcase_ts_hadv_test>`
- ``UPWELLING`` — :ref:`Upwelling <testcase_upwelling>`
- ``VORTEX`` — :ref:`Baroclinic Vortex <testcase_vortex>`
- ``RIP``, ``RIP_TOPO_2D``, ``BISCA``, ``GRANDPOPO`` — :ref:`Rip Current <rip_current>`
- ``FLASH_RIP`` — :ref:`Flash Rips <flashrip>`
- ``ANA_DUNE``, ``DUNE``, ``DUNE3D`` — :ref:`Sediment test cases <sediment>`
- ``ESTUARY``, ``ESTUARY_SQUARE`` — :ref:`Sediment test cases <sediment>`
- ``RIVER`` — :ref:`River Runoff <testcase_river>`
- ``SEAGRASS`` — :ref:`Seagrass <TESTCASE_SEAGRASS>`
- ``SED_TOY``, ``SED_TOY_CONSOLID``, ``SED_TOY_FLOC_0D``, 
  ``SED_TOY_FLOC_1D``, ``SED_TOY_RESUSP``, ``SED_TOY_ROUSE`` — :ref:`Sediment test cases <sediment>`
- ``SC_KATO_PHILLIPS``, ``SC_WILLIS_DEARDORFF``, ``SC_DIURNAL_CYCLE``, ``SC_FORCED_EKBBL``,
  ``SC_FORCED_DBLEEK``, ``SC_FORCED_NONROTBBL``, 
  ``SC_FORCED_OSCNONROTBBL`` — Single column test cases, no dedicated page yet

Each test case ``<case>`` is defined by the ``cppdefs_<case>.h``,
``param_<case>.h`` and ``croco_<case>.nml`` files of its ``TEST_CASES``
subdirectory, along with its input files and plot scripts.
To compile and run a test case, create its configuration from the CROCO
root directory with the ``-c <case>`` option of ``create_config.bash``.
All the files of the test case directory are copied into the configuration,
and ``cppdefs_<case>.h``, ``param_<case>.h`` and ``croco_<case>.nml`` are
copied as ``cppdefs.h``, ``param.h`` and ``croco.nml``. A sub-case without
its own file uses the one of its parent case (e.g. ``param_IGW.h`` for
``IGW_NBQ``). Then compile with ``jobcomp`` and run the test case in the
configuration directory:

::

    ./create_config.bash -d ~/CONFIGS -n <case> -c <case>
    cd ~/CONFIGS/<case>
    ./jobcomp
    ./croco croco.nml

``./create_config.bash -c list`` lists the test case names that can be given
to ``-c``, by ``TEST_CASES`` directory.

.. note::

    The ``TEST_CASES`` directory is not copied into the configuration:
    the namelists of the test cases name their input files without path,
    as these files are copied next to them.

.. tip::

    All test cases are provided with Python plot scripts (and for some Matlab scripts also) to
    obtain a figure illustrating each one.



.. toctree::
   :maxdepth: 2

   model.test_cases.basin
   model.test_cases.canyon
   model.test_cases.equator
   model.test_cases.innershelf
   model.test_cases.river
   model.test_cases.overflow
   model.test_cases.seamount
   model.test_cases.shelfront
   model.test_cases.soliton
   model.test_cases.thacker
   model.test_cases.upwelling
   model.test_cases.vortex
   model.test_cases.internal
   model.test_cases.igw
   model.test_cases.jet
   model.test_cases.shoreface
   model.test_cases.rip
   model.test_cases.flashrip
   model.test_cases.sandbar
   model.test_cases.swash
   model.test_cases.tank
   model.test_cases.acoustic
   model.test_cases.grav_adj
   model.test_cases.isoliton
   model.test_cases.kh_inst
   model.test_cases.ts_hadv_test.rst
   model.test_cases.sediment.rst
   model.test_cases.kilpatrick.rst
   model.test_cases.seagrass.rst
