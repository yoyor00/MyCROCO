#======================================================================
# CROCO is a branch of ROMS developped at IRD, INRIA, 
# Ifremer, CNRS and Univ. Toulouse III  in France
# The two other branches from UCLA (Shchepetkin et al)
# and Rutgers University (Arango et al) are under MIT/X style license.
# CROCO specific routines (nesting) are under CeCILL-C license.
#
# CROCO website : http://www.croco-ocean.org
#======================================================================
#
# Universal machine independent makefile for ROMS model
#
#======================================================================
# Set machine dependent definitions and rules.
#======================================================================

include Makedefs

# The bit-identical block below introduces rules before 'all'; keep 'all' as
# the default goal whatever the order of the file.
.DEFAULT_GOAL := all

#======================================================================
# Model Configuration:
#======================================================================
# SRCS: source codes files are sorted into groups, separated by
# blanc lines:
#   1) main driving part;		 2) 2D time stepping engine;
#   3) 3D time stepping engine;		 4) non-hydrostatic engine
#   5) sea-water EOS;			 6) vertical mixing schemes;
#   7) on-fly model diagnostics;	 8) netCDF I/O routines;
#   9) main forcing;			10) Wave forcing routines;
#  11) Online surface forcing;		12) Floats routines;
#  13) Station diagnostics;		14) biology/sediment routines;
#  15) PISCES biology;			16) MPI routines;
#  17) AGRIF routines;			18) OASIS coupling interface;
#
# SRC90: additional F90 routines for PISCES code and Non-hydrostatic
#        analysis routines
#======================================================================

 SRCS = step.F\
	init_scalars.F	init_arrays.F	set_weights.F\
	set_scoord.F	ana_grid.F	setup_grid1.F	setup_grid2.F\
	set_nudgcof.F	ana_initial.F	analytical.F	zonavg.F\
\
	step2d.F 	u2dbc.F		v2dbc.F		zetabc.F\
	obc_volcons.F\
\
	pre_step3d.F	step3d_t.F	step3d_uv1.F	step3d_uv2.F\
	prsgrd.F	rhs3d.F		set_depth.F	omega.F\
	uv3dmix.F	uv3dmix_spg.F	t3dmix.F	t3dmix_spg.F\
	hmix_coef.F	wetdry.F	wavedry.F\
	u3dbc.F		v3dbc.F		t3dbc.F\
\
	step3d_fast.F\
	step3d_w.F	rhs3d_w_nh.F	initial_nbq.F	grid_nbq.F\
	unbq_bc.F	vnbq_bc.F	wnbq_bc.F	rnbq_bc.F\
	w3dbc.F		nbq_bry_store.F\
\
	rho_eos.F	ab_ratio.F	alfabeta.F      alfabeta_k.F\
\
	ana_vmix.F	lmd_vmix.F 	gls_mixing.F\
	lmd_skpp.F	lmd_bkpp.F	lmd_swfrac.F	lmd_wscale.F\
\
	diag.F		wvlcty.F	checkdims.F	grid_stiffness.F\
	bio_diag.F\
	debug.F\
\
	param.F    ncscrum.F   scalars.F\
	output.F	put_global_atts.F\
	nf_fread.F	nf_fread_x.F	nf_fread_y.F	nf_read_bry.F\
	lenstr.F	closecdf.F	insert_node.F\
	fillvalue.F	nf_add_attribute.F		set_cycle.F\
	def_grid_2d.F   def_grid_3d.F   def_his.F       def_rst.F\
	def_diags.F	def_diagsM.F	def_bio_diags.F\
	wrt_grid.F      wrt_his.F       wrt_avg.F	wrt_rst.F\
	wrt_diags.F	wrt_diags_avg.F	wrt_diagsM.F	wrt_diagsM_avg.F\
	wrt_bio_diags.F	wrt_bio_diags_avg.F\
	set_avg.F	set_diags_avg.F	set_diagsM_avg.F\
	set_bio_diags_avg.F\
	def_diags_vrt.F	wrt_diags_vrt.F\
	set_diags_vrt.F	set_diags_vrt_avg.F	wrt_diags_vrt_avg.F\
	def_diags_ek.F	wrt_diags_ek.F\
	set_diags_ek.F	set_diags_ek_avg.F	wrt_diags_ek_avg.F\
	def_diags_pv.F	wrt_diags_pv.F\
	set_diags_pv.F	set_diags_pv_avg.F	wrt_diags_pv_avg.F\
	def_diags_eddy.F\
	set_diags_eddy_avg.F	wrt_diags_eddy_avg.F\
	def_surf.F	wrt_surf.F\
	set_surf_avg.F	wrt_surf_avg.F\
\
	get_grid.F	get_initial.F	get_vbc.F	get_wwave.F\
	get_tclima.F    get_uclima.F    get_ssh.F       get_sss.F\
	get_smflux.F    get_stflux.F    get_srflux.F    get_sst.F\
	get_tides.F\
	clm_tides.F     get_bulk.F      bulk_flux.F\
	get_bry.F       get_bry_bio.F	sstskin.F\
	get_psource.F   get_psource_ts.F get_btflux.F\
\
	mrl_wci.F  	wkb_wwave.F 	wkbbc.F		get_bry_wkb.F\
\
	online_bulk_var.F		online_get_bulk.F\
	online_interp.F			online_interpolate_bulk.F\
	online_set_bulk.F		online_interpolate_3d_bulk.F\
\
	init_sta.F	wrt_sta.F	step_sta.F	interp_sta.F\
	def_sta.F	init_arrays_sta.F\
\
	biology.F	o2sato.F	sediment.F	bbl.F\
\
	MPI_Setup.F	MessPass2D.F	MessPass3D.F	exchange.F\
\
	zoom.F		update2D.F	set_nudgcof_fine.F\
	zoombc_2D.F	zoombc_3D.F	uv3dpremix.F\
	t3dpremix.F     update3D.F	zoombc_3Dfast.F\
	Agrif2Model.F\
\
	send_xios_diags.F\
\
	cpl_prism_define.F	cpl_prism_put.F 	cpl_prism_init.F\
	cpl_prism_get.F 	cpl_prism_getvar.F      cpl_prism_grid.F\
\
	lagr_hydro_interface.F module_substance.F  module_OBSTRUCTIONS.F\
	foil_hydro_interface.F\
\
	abl_step.F  abl_ini.F  abl_tke.F\
	wrt_abl_his.F  def_abl_his.F\
	wrt_abl_avg.F set_abl_avg.F\
\
	online_spectral_diags.F var3d_oa_out.F var2d_oa_out.F\
	scal0d_oa_out_loc.F scal0d_oa_out_full.F\
	output_oa.F\
	copy_to_devices.F exchange_device_host.F init_acc.F



 SRCS90 = \
	timings.F90\
	croco.F90	croco_initialize.F90	croco_finalize.F90\
	cppdefs_info.F90\
	croco_namelist.F90\
	mod_tides_mas.F90\
	croco_namelist_read.F90 croco_namelist_init.F90 croco_namelist_check.F90\
	stoexternal.F90	storng_kiss.F90	storng_ziggurat.F90	storng_testmpi.F90\
	stosobolseq.F90	stoarray.F90	stokernel.F90	stodiff.F90	stowhite.F90\
	stobulk.F90	stomarginal.F90	storst.F90	stopar.F90	stomod.F90\
	ensmpi.F90	stostress.F90   stoalloc.F90    stogls.F90\
	buffer.F90\
	par_pisces.F90	oce_trc.F90	trc.F90		sms_pisces.F90\
	in_out_manager.F90	iom.F90	lib_mpp.F90		prtctl.F90\
	p4zche.F90	p4zint.F90		p4zlys.F90	p4zflx.F90\
	p4zlim.F90	p4zsink.F90		p4zmicro.F90	p4zmeso.F90\
	p4zmort.F90	p4zopt.F90		p4zprod.F90	p4zrem.F90\
	p4zbc.F90	p4zsed.F90		p4zdiaz.F90\
	p4zagg.F90	p4zfechem.F90		p4zligand.F90	p4zpoc.F90\
	p2zlim.F90	p2zmicro.F90		p2zmort.F90	p2zprod.F90\
	p5zmicro.F90	p5zmort.F90		p5zprod.F90\
	p5zlim.F90	p5zmeso.F90		p4zbio.F90	p4zsms.F90\
	trcsink.F90	trcwri_pisces.F90	trcnam_pisces.F90\
	trcsms_pisces.F90	trcini_pisces.F90	pisces_ini.F90\
	oce_sed.F90		par_sed.F90	sedadv.F90\
	sedbtb.F90		sedchem.F90	sedco3.F90\
	seddsr.F90		seddta.F90	sed.F90\
	seddsrjac.F90	sedfunc.F90		sedjac.F90	sedsol.F90\
	sedini.F90	sedinitrc.F90		sedinorg.F90	sedmat.F90\
	sedmodel.F90		sed_oce.F90	sedorg.F90\
	sedrst.F90	sedsfc.F90		sedstp.F90	sedwri.F90\
	trosk.F90	setavg_sed.F90\
	module_parameter_oa.F90 module_grd_oa.F90\
	module_oa_time.F90	module_oa_space.F90 module_oa_periode.F90\
	module_oa_variables.F90	module_oa_type.F90 module_tile_oa.F90\
	module_oa_level.F90 module_oa_interface.F90 var_oa.F90\
	tools_string.F90\
	tools_calendar.F90\
	flocmod.F90 comsubstance.F90 submassbalance.F90 substance.F90\
	OBSTRUCTIONS1DV.F90 com_OBSTRUCTIONS.F90 init_OBSTRUCTIONS.F90\
	OBSTRUCTIONS.F90 plug_OBSTRUCTIONS.F90\
	MUSTANG_namelist.F90 comMUSTANG.F90 dredging.F90 lateral_erosion.F90\
	coupler_MUSTANG.F90 mustang_vandera.F90 sed_MUSTANG_CROCO.F90\
	sed_MUSTANG.F90 initMUSTANG.F90 plug_MUSTANG_CROCO.F90 \
	comionc4.F90 ionc4.F90 lagr_comtraj.F90 lagr_trajectools.F90 lagr_trajmpi.F90 \
	lagr_trajinitsave.F90 lagr_traject3d.F90 lagr_plug_croco.F90\
	foil_ibmtools.F90 foil_ibmmove.F90 foil_debmodel.F90 foil_ibm.F90 foil_plug_croco.F90

#
# Deterministic math module (jobcomp --bit-identical-run).
# ============= ==== ====== ==========
# 'math_bit_identical.F90' is always built, in one of two modes selected by
# the CROCO_BIT_IDENTICAL_RUN macro: normally it exports only pow(), so the
# compiler intrinsics stay in effect (a real-exponent ** now goes through the
# general real-power path instead of the compiler's strength reduction, which
# may move the last bits);
# with the option enabled it exports sin, cos, ..., sqrt, pow and shadows them
# with the same code on host and device.  All program units carry
# 'use math_bit_identical' (injected after CPP), so one source tree serves
# both modes.
#
BITMATH_OBJS = math_bit_identical.o

SRCS90 += math_bit_identical.F90

# The math source gets its own rule: it is plain Fortran with no #include of
# the model headers, no timing annotations and no loops to rewrite, and the
# injector skips it (it defines the module).  This also keeps it out of
# AGRIF's 'conv' pass, whose parser rejects BOZ literals such as
# z'7FF0000000000000' (Makedefs.generic.AGRIF applies it to every .F90 of the
# build).
math_bit_identical.o: math_bit_identical.F90
	$(CPP) -P $(CPPFLAGS) $< > $*_.f90
	$(CFT) -c $(FFLAGS) $*_.f90 -o $*.o

AMRDIR = AGRIF/AGRIF_YOURFILES

#======================================================================

TOOLS = mpc partit ncjoin ncrename


RCS = $(SRCS:.F=.f)

RCS90 = $(SRCS90:.F90=.f90)

OBJS = $(RCS:.f=.o)
OBJS90 = $(RCS90:.f90=.o)

$(filter-out $(BITMATH_OBJS),$(OBJS) $(OBJS90)): $(BITMATH_OBJS)

SBIN = croco

# Generated by make_depend.py; named once here so the `depend` rule and
# the include at the bottom of this file cannot drift apart.
DEPFILE = Make.depend

AMRRCS=$(AMRSRCS:.F=.f)

AMROBJS=$(AMRRCS:.f=.o)


%.mod : %.o
	@touch $@


#
# Everything
# ==========
all: tools depend $(SBIN)

#
# Executable file.
# ========= =====
#
$(SBIN):   $(OBJS90) $(OBJS)
	 $(LDR) $(FFLAGS) $(LDFLAGS) -o a.out $(OBJS90) $(OBJS) $(LCDF) $(LMPI)
	 mv a.out $(SBIN)

#
# Auxiliary utility programs and List of Dependecies:
# ========= ======= ======== === ==== == ============
#

tools: $(TOOLS)

mpc: mpc.F
	$(CPP) -P $(CPPFLAGS) mpc.F > mpc_.f
	$(LDR) $(FFLAGS) $(LDFLAGS) -o mpc mpc_.f

$(OBJS): mpc

# cppdefs_info.F90 bakes in inputs make cannot see as prerequisites: the
# git state (code_version, --dirty) and the md5 of the files listed in
# local_files.txt by jobcomp.  The generator therefore runs on every
# make and rewrites the file only when its content changes, so an
# unchanged module keeps its timestamp and recompiles nothing.
LOCAL_FILES = local_files.txt

checkdefs: cppdefs_info.F90

cppdefs_info.F90: FORCE
	python3 gen_cppdefs_info.py --cpp="$(CPP)" --cppflags="$(CPPFLAGS)" \
		--srcdir="$(CROCO_SRC_DIR)" --local-files=$(LOCAL_FILES) -o $@

.PHONY: FORCE
FORCE:


# The utility programs link objects (lenstr.o, insert_node.o) that are built
# through the injected pattern rules, so they carry 'use math_bit_identical'.
# Injection alone does not create a link dependency: like cppcheck/srcscheck,
# these tools only need the math objects if a shared source actually calls a
# shadowed intrinsic, which none of them do.
partit: partit.F insert_node.o lenstr.o
	$(CPP) -P $(CPPFLAGS) partit.F > partit._.f
	$(CFT) -c $(FFLAGS) partit._.f -o partit.o
	$(LDR) $(FFLAGS) $(LDFLAGS) -o partit partit.o insert_node.o  lenstr.o $(LCDF)

ncjoin: ncjoin.F lenstr.o mpc
	$(CPP) -P $(CPPFLAGS) ncjoin.F | ./mpc  > ncjoin._.f
	$(CFT) -c $(FFLAGS) ncjoin._.f -o ncjoin.o
	$(LDR) $(FFLAGS) $(LDFLAGS) -o ncjoin ncjoin.o lenstr.o $(LCDF)


ncrename: ncrename.F lenstr.o mpc
	$(CPP) -P $(CPPFLAGS) ncrename.F | ./mpc > ncrename._.f
	$(CFT) -c $(FFLAGS) ncrename._.f -o ncrename.o
	$(LDR) $(FFLAGS) $(LDFLAGS) -o ncrename ncrename.o lenstr.o $(LCDF)

depend: checkdefs
	./make_depend.py -o $(DEPFILE) *.F90 *.F

mymodules: $(MOBJS) $(AMROBJS)
#
# Target to create tar file.
# ====== == ====== === =====
#
tarfile:
	tar cvf croco.tar --exclude=cppdefs_info.F90 --exclude=local_files.txt \
		Make* *.h *.F *.F90 *.nml *.nml.*
#
# Cleaning:
# =========
#
rmtools:
	/bin/rm -f $(TOOLS)
clean:
	/bin/rm -rf core *.o $(AMRDIR)/*.o *.i *.s *.f *.f90 *.f1 *.f2 *.tmp *.trace *.mod ${COMP_FILES} cppdefs_info.F90

clobber: clean
	/bin/rm -rf $(SBIN) $(TOOLS) ./rii_files local_files.txt


plotter: plotter.F
	f77 -n32 -o plotter plotter.F $(LIBNCAR)

#
# Special treatment for barrier function:
# THERE SHALL BE NO OPTIMIZATION HERE!!!!
#
my_barrier.o: my_barrier.f
	$(CFT) -c -O0 my_barrier.f

#
# When timings are enabled, `make depend` scans the original *.F/*.F90
# sources, where the timing annotations are still comments.
#
# The math module objects are excluded on both sides: they do not use timings,
# and making them depend on timings.o (while every other object already depends
# on the math module) would close a dependency cycle.
ifeq ($(CROCO_TIMINGS),1)
$(filter-out timings.o $(BITMATH_OBJS),$(OBJS) $(OBJS90)): timings.o
endif

#
# Include automatically generated dependency list:
#

-include $(DEPFILE)
