##########################################################
#  CROCO build system, under CeCILL-C
#  From Sébastien Valat (INRIA & LJK) - 2023
#  CROCO website : http://www.croco-ocean.org
##########################################################

##########################################################
# python
import os
import re
import glob
import json
import shutil
import platform
import subprocess
from datetime import timedelta
import f90nml


# internal
from .config import Config
from .helpers import (
    move_in_dir,
    apply_vars_in_str,
    Messaging,
    patch_lines,
    copy_tree_with_absolute_symlinks,
    parse_datetime,
    replace_symlink,
    substitute_angle_vars,
    run_shell_command,
)
from .hyperfine import run_hyperfine
from .check import compare_netcdf_files
from .crocosetup.jobcomp import JobcompCrocoSetup
from .rawdrawer import RawDrawer


##########################################################
class Croco:
    def __init__(
        self, config: Config, case_name: str, variant_name: str, restarted: bool
    ):
        # keep track
        self.config = config
        self.case_name = case_name
        self.variant_name = variant_name
        self.restarted = restarted
        if self.restarted:
            self.full_name = f"{case_name}-{variant_name}-rst"
        else:
            self.full_name = f"{case_name}-{variant_name}"

        # build directory name
        self.dirname = self.calc_rundir(variant_name, case_name, restarted)
        self.dirname = os.path.abspath(self.dirname)
        self.dirname_result = self.calc_resdir(variant_name, case_name, restarted)
        self.dirname_result = os.path.abspath(self.dirname_result)

        # extract infos
        self.case = config.config["cases"][case_name]
        self.variant = config.config["variants"][variant_name]

        # namelist file: must exist. All the files of its TEST_CASES
        # directory (namelist, and the input files it names without path)
        # are copied in the builddir, so it is used there by its name only
        # (CLI arg to ./croco run from the builddir, and patched in-place
        # there - an absolute source-tree path would point at the wrong copy)
        #
        # Convention: TEST_CASES/<CASE>/croco_<CASE>.nml
        _case = self.case["case"]
        _nml_relpath = self.resolve_case_file(
            "nml_file",
            "TEST_CASES/%s/croco_%s.nml" % (_case, _case),
            absolute=False,
            must_exist=True,
        )
        self.croco_case_dir = os.path.join(
            self.config.croco_source_dir, os.path.dirname(_nml_relpath)
        )
        self.croco_nmlfile = os.path.basename(_nml_relpath)

        # pre-resolved, single-case cppdefs.h/param.h
        # Convention: TEST_CASES/<CASE>/cppdefs_<CASE>.h  TEST_CASES/<CASE>/param_<CASE>.h
        self.croco_cppdefsfile = self.resolve_case_file(
            "cppdefs_file",
            "TEST_CASES/%s/cppdefs_%s.h" % (_case, _case),
        )
        self.croco_paramfile = self.resolve_case_file(
            "param_file",
            "TEST_CASES/%s/param_%s.h" % (_case, _case),
        )

        # pre-resolved AGRIF_FixedGrids.in, only used if the case actually
        # enables the AGRIF cpp key (checked once cppdefs.h is resolved)
        # Convention: TEST_CASES/<CASE>/AGRIF_FixedGrids_<CASE>.in
        self.croco_agrif_fixedgrids_file = self.resolve_case_file(
            "agrif_fixedgrids_file",
            "TEST_CASES/%s/AGRIF_FixedGrids_%s.in" % (_case, _case),
        )

        self.croco_build = JobcompCrocoSetup(
            self.config, self.dirname, self.variant["tuning_familly"]
        )

    def resolve_case_file(
        self,
        override_key: str,
        default_relpath: str,
        absolute: bool = True,
        must_exist: bool = False,
    ) -> str:
        """
        Resolve an optional per-case file override (e.g. "cppdefs_file" /
        "param_file" / "nml_file"), falling back to a default relative path
        under croco_source_dir.

        absolute: return the absolute path (for files copied as a source,
        e.g. cppdefs_file/param_file) or the relative path as given/derived
        (for files consumed relative to the build dir, e.g. nml_file).

        must_exist: if True, a missing file is always an error, whether it
        came from an explicit override or the auto-derived default (e.g.
        nml_file, which should always exist). If False (default), a
        missing AUTO-DERIVED default silently returns None (expected for
        cases with no matching file - caller falls back to legacy
        behavior); an explicit override is still always an error if
        missing.
        """
        explicit = self.case.get(override_key)
        relpath = explicit or default_relpath
        abspath = os.path.join(self.config.croco_source_dir, relpath)
        if os.path.isfile(abspath):
            return abspath if absolute else relpath
        if explicit or must_exist:
            raise Exception(f"Case '{self.case_name}': {override_key} '{relpath}' not found.")
        return None

    def calc_rundir(self, variant_name, case_name, restarted):
        if restarted:
            return f"{self.config.workdir}/{case_name}/{variant_name}-rst"
        else:
            return f"{self.config.workdir}/{case_name}/{variant_name}"

    def calc_resdir(self, variant_name, case_name, restarted):
        if restarted:
            return f"{self.config.results}/{case_name}/{variant_name}-rst"
        else:
            return f"{self.config.results}/{case_name}/{variant_name}"

    def reset(self):
        # display
        Messaging.step("Reset")

        # rm the old one
        shutil.rmtree(self.dirname, ignore_errors=True)

    def manage_dir_and_paths(self):
        dirname = self.dirname
        dirname_result = self.dirname_result
        os.makedirs(dirname, exist_ok=True)
        os.makedirs(dirname_result, exist_ok=True)
        # link data dir
        if "croco_files_path" in self.case:
            self.input_dir = os.path.join(
                self.config.data_root_path, self.case["croco_files_path"]
            )
            if not (os.path.isdir(self.config.data_root_path)):
                Messaging.step_error(
                    "Folder data_root_path not found :  %s" % self.config.data_root_path
                )
                raise Exception("Folder not found : %s" % self.config.data_root_path)

            if not (os.path.isdir(self.input_dir)):
                Messaging.step_error(
                    "Folder for input data not found :  %s" % self.input_dir
                )
                raise Exception("Folder not found : %s" % self.input_dir)
            copy_tree_with_absolute_symlinks(self.input_dir, dirname)

    def configure(self):
        # Configure
        Messaging.step("Configure")
        # extract some needed vars
        croco_source_dir = self.config.croco_source_dir

        tuning_familly = self.variant["tuning_familly"]
        if self.config.debug:
            tuning_flags = self.config.host["tuning"][tuning_familly]["debug"]
        else:
            tuning_flags = self.config.host["tuning"][tuning_familly]["standard"]
        tuning_flags_extra = self.config.host["tuning"][tuning_familly]["extra"]

        # create dir
        self.manage_dir_and_paths()

        # extract options
        configure_variant_options = self.variant["configure"]
        configure_case_option = f"--with-case={self.case['case']}"
        configure_compiler_option = ""
        if tuning_flags != "":
            configure_compiler_option = f'FFLAGS="{tuning_flags} {tuning_flags_extra}"'

        # Add cppkeys
        configure_cppkeys_options = ""
        # A variant can require a key (e.g. OPENACC for the MPI GPU build) even
        # if the case does not; jobcomp keeps only the last --with-keys, so
        # case and variant keys must be merged into one option.
        cppkeys = dict(self.case.get("cppkeys", {}))
        cppkeys.update(self.variant.get("cppkeys", {}))
        if cppkeys:
            reshape = [f"{'+' if value else '-'}{key}" for key, value in cppkeys.items()]
            configure_cppkeys_options = f"--with-keys={','.join(reshape)}"

        # build command
        command = "%s/configure %s %s %s %s" % (
            croco_source_dir,
            configure_compiler_option,
            configure_case_option,
            configure_cppkeys_options,
            configure_variant_options,
        )
        command = apply_vars_in_str(
            command, {"case": self.case, "tuning": self.config.host["tuning"]}
        )

        # jump in & configure
        self.croco_build.configure(
            command,
            cppdefs_file=self.croco_cppdefsfile,
            param_file=self.croco_paramfile,
        )

        # files of the case TEST_CASES directory (namelist and input files)
        self.copy_case_files()

        # AGRIF nesting is only meaningful once cppdefs.h is fully resolved
        # (master file + per-case cppdefs_file + cppkeys toggles), so detect
        # it from the build rather than from the raw case config.
        if self.croco_build.cppdef_h_is_defined("AGRIF"):
            if self.croco_agrif_fixedgrids_file is None:
                raise Exception(
                    f"Case '{self.case_name}': AGRIF is enabled but no "
                    f"AGRIF_FixedGrids.in was found for case '{self.case['case']}' "
                    f"(expected TEST_CASES/{self.case['case']}/"
                    f"AGRIF_FixedGrids_{self.case['case']}.in, or set "
                    f"'agrif_fixedgrids_file' in the case config)."
                )
            Messaging.step(
                f"Use case AGRIF_FixedGrids.in : {self.croco_agrif_fixedgrids_file}"
            )
            shutil.copyfile(
                self.croco_agrif_fixedgrids_file,
                os.path.join(self.dirname, "AGRIF_FixedGrids.in"),
            )

        # XIOS (independent of OASIS coupling - a case may use XIOS alone)
        if self.croco_build.cppdef_h_is_defined("XIOS"):
            xios_dir = self.config.host.get("xios_dir")
            if not xios_dir:
                raise Exception(
                    f"Case '{self.case_name}': XIOS is enabled but no 'xios_dir' "
                    f"was declared for host '{self.config.use_host_config}' "
                    f"(see hosts.<name>.xios_dir in libs/schema.json) - point "
                    f"it at an XIOS install (containing lib/libxios.a, inc/, "
                    f"bin/xios_server.exe)."
                )
            self.croco_build.set_xios_dir(xios_dir)
            self.setup_xios()

        # COUPLING
        if self.croco_build.cppdef_h_is_defined(
            "OA_COUPLING"
        ) or self.croco_build.cppdef_h_is_defined("OW_COUPLING"):
            oasis_dir = self.config.host.get("oasis_dir")
            if not oasis_dir:
                raise Exception(
                    f"Case '{self.case_name}': OASIS coupling is enabled but no "
                    f"'oasis_dir' was declared for host '{self.config.use_host_config}' "
                    f"(see hosts.<name>.oasis_dir in libs/schema.json) - point it at "
                    f"an OASIS3-MCT install (containing lib/libpsmile.*.a etc.)."
                )
            self.croco_build.set_oasis_dir(oasis_dir)
            self.build_components(oasis_dir)
            self.prepare_coupling_inputs()

    def build_components(self, oasis_dir: str):
        """
        Build the extra executable(s) coupled to the ocean component through
        OASIS (the case's "components" dict). Each entry gets its own build,
        separate from jobcomp.
        """
        for comp_name, comp in self.case.get("components", {}).items():
            Messaging.step(f"Build coupling component : {comp_name}")
            kind = comp["kind"]
            if kind == "toy":
                self.build_toy_component(comp_name, comp, oasis_dir)
            else:
                raise Exception(
                    f"Case '{self.case_name}': unsupported component kind "
                    f"'{kind}' for component '{comp_name}'."
                )

    def build_toy_component(self, comp_name: str, comp: dict, oasis_dir: str):
        """
        Build one TOY_IN-based coupling component
        TOY_IN ships generic read_namelist.F90_<flavor>/toy_model.F90_<flavor> 
        source pairs per model flavor (atm/oce/wav), symlinked to the plain 
        names the Makefile rules expect (not called through make_toy_compil.sh, 
        which unconditionally (re)builds all 3 flavors via 
        "for toytype in atm oce wav").

        Builds into its own copy of TOY_IN under the run directory
        """
        croco_source_dir = self.config.croco_source_dir
        flavor = comp["toy_flavor"]
        build_dir = os.path.join(self.dirname, f"TOY_IN_{comp_name}")

        shutil.rmtree(build_dir, ignore_errors=True)
        shutil.copytree(
            os.path.join(croco_source_dir, "SCRIPTS/SCRIPTS_COUPLING/TOY_IN"),
            build_dir,
        )

        with move_in_dir(build_dir):
            replace_symlink(f"read_namelist.F90_{flavor}", "read_namelist.F90")
            replace_symlink(f"toy_model.F90_{flavor}", "toy_model.F90")
            run_shell_command(
                "make -f Makefile.Linux clean",
                logfilename=f"make_{comp_name}_clean.log",
                capture=self.config.capture,
            )
            run_shell_command(
                f"make -f Makefile.Linux CPL='{oasis_dir}'",
                logfilename=f"make_{comp_name}.log",
                capture=self.config.capture,
            )

        exe_path = os.path.join(self.dirname, comp["exe"])
        shutil.copyfile(os.path.join(build_dir, "toy_model"), exe_path)
        shutil.copymode(os.path.join(build_dir, "toy_model"), exe_path)

    def prepare_coupling_inputs(self):
        """
        Stage the OASIS-side inputs for a coupled run:
         - per-component forcing/grid netcdf files, derived from each
           component's "forcing_file" via OASIS_SCRIPTS/create_oasis_toy_files.sh
           (needs the NCO tools: ncks/ncap2/ncrename/ncatted);
         - the zero-valued OASIS restarts declared in "oasis_restarts", in
           order (a restart's grid_file may be produced by an earlier
           component's forcing/grid step above, e.g. grid_wav.nc);
         - the namcouple and each component's namelist, with their "<key>"
           placeholders substituted from the case's "template_vars".
        """
        for tool in ("ncks", "ncap2", "ncrename", "ncatted"):
            if shutil.which(tool) is None:
                raise Exception(
                    f"Case '{self.case_name}': OASIS coupling needs the NCO tools "
                    f"(ncks/ncap2/ncrename/ncatted) on PATH - '{tool}' not found."
                )

        scripts_toolbox = os.path.join(
            self.config.croco_source_dir, "SCRIPTS/SCRIPTS_COUPLING/SCRIPTS_TOOLBOX"
        )
        oasis_scripts = os.path.join(scripts_toolbox, "OASIS_SCRIPTS")
        template_vars = self.case.get("template_vars", {})

        # --debug truncates croco's own run to a handful of steps
        # (apply_debug_patches -> change_nml_end_date), independently of the
        # namcouple/TOY nml, whose "runtime"/"toytimes" are templated from
        # the case's full, non-debug duration. Left unpatched, the TOY
        # component keeps expecting coupling exchanges that croco (already
        # exited) will never send, and hangs forever in its next OASIS_GET -
        # observed as croco completing fine while the overall mpirun job
        # never returns. Override with case["template_vars_debug"] 
        if self.config.debug:
            template_vars = {
                **template_vars,
                **self.case.get("template_vars_debug", {}),
            }

        with move_in_dir(self.dirname):
            # per-component forcing/grid files (must run before
            # oasis_restarts below, which may depend on a grid file
            # produced here, e.g. grid_wav.nc)
            for comp_name, comp in self.case.get("components", {}).items():
                if "forcing_file" not in comp:
                    continue
                Messaging.step(
                    f"Prepare {comp_name} forcing/grid files from {comp['forcing_file']}"
                )
                out_file = f"toy_{comp['toy_flavor']}.nc"
                run_shell_command(
                    f"SCRIPTDIR='{scripts_toolbox}' "
                    f"'{oasis_scripts}/create_oasis_toy_files.sh' "
                    f"'{comp['forcing_file']}' '{out_file}' "
                    f"{comp['forcing_model']} {comp['forcing_timerange']}",
                    logfilename=f"create_oasis_toy_files_{comp_name}.log",
                    capture=self.config.capture,
                )

            # zero-valued OASIS restarts
            for restart in self.case.get("oasis_restarts", []):
                Messaging.step(
                    f"Prepare OASIS restart {restart['out_file']} ({restart['model']})"
                )
                varlist = " ".join(restart["vars"])
                run_shell_command(
                    f"'{oasis_scripts}/create_oasis_restart_from_calm_conditions.sh' "
                    f"'{restart['grid_file']}' '{restart['out_file']}' "
                    f"{restart['model']} \"{varlist}\"",
                    logfilename=f"create_oasis_restart_{restart['out_file']}.log",
                    capture=self.config.capture,
                )

            # namcouple
            if "namcouple" in self.case:
                namcouple_src = os.path.join(
                    self.config.croco_source_dir, self.case["namcouple"]
                )
                if not os.path.isfile(namcouple_src):
                    raise Exception(
                        f"Case '{self.case_name}': namcouple "
                        f"'{self.case['namcouple']}' not found."
                    )
                Messaging.step(f"Use case namcouple : {self.case['namcouple']}")
                shutil.copyfile(namcouple_src, "namcouple")
                namcouple_vars = dict(template_vars)
                if "runtime" in namcouple_vars and "ocedt" in namcouple_vars:
                    namcouple_vars["runtime"] += namcouple_vars["ocedt"]
                substitute_angle_vars("namcouple", namcouple_vars)

            # per-component namelist - destination filename is hardcoded in
            # each TOY_IN flavor's read_namelist.F90_<flavor>
            # (OPEN(..., FILE='TOYNAMELIST.nam.<flavor>')), not configurable.
            for comp_name, comp in self.case.get("components", {}).items():
                if "nml_file" not in comp:
                    continue
                nml_src = os.path.join(self.config.croco_source_dir, comp["nml_file"])
                if not os.path.isfile(nml_src):
                    raise Exception(
                        f"Case '{self.case_name}': component '{comp_name}' nml_file "
                        f"'{comp['nml_file']}' not found."
                    )
                nml_dest = f"TOYNAMELIST.nam.{comp['toy_flavor']}"
                Messaging.step(f"Use {comp_name} namelist : {comp['nml_file']}")
                shutil.copyfile(nml_src, nml_dest)
                substitute_angle_vars(nml_dest, template_vars)

    def setup_xios(self):
        """
        Generate the XIOS XML configuration (iodef.xml, context_croco.xml,
        domain_def_croco.xml, field_def_croco.xml, file_def_croco.xml) for
        this case into the build/run directory, using
        XIOS/process_xios_xml.sh.

        Relies on the resolved cppdefs.h (case "cppkeys" already applied) to
        pick the right iodef.xml: BENCH only ever drives the ocean
        component (no WRF/ATM_XIOS), and OASIS is detected from
        OA_COUPLING/OW_COUPLING so that iodef.xml_croco_xios(_wrf_noxios) is
        selected accordingly by the script.
        """
        Messaging.step("Setup XIOS xml files")

        croco_source_dir = self.config.croco_source_dir
        use_oasis = self.croco_build.cppdef_h_is_defined(
            "OA_COUPLING"
        ) or self.croco_build.cppdef_h_is_defined("OW_COUPLING")

        # XIOS_NAM_DIR is set equal to RUNDIR (the build dir, where the
        # croco executable lives and will run from) so the script reuses
        # the already-resolved per-case cppdefs.h in place instead of
        # copying the master one.
        command = (
            f'ROOT_DIR="{croco_source_dir}" '
            f'XIOS_NAM_DIR="{self.dirname}" '
            'OCE_XIOS="TRUE" ATM_XIOS="FALSE" '
            f'USE_OASIS="{"TRUE" if use_oasis else "FALSE"}" '
            f'"{croco_source_dir}/XIOS/process_xios_xml.sh"'
        )

        with move_in_dir(self.dirname):
            run_shell_command(
                command,
                logfilename="process_xios_xml.log",
                capture=self.config.capture,
            )

    def compile(self):
        # display
        Messaging.step("Compile")

        # extract some needed vars
        croco_build = self.croco_build

        # jump in & build
        croco_build.make(self.config.make_jobs)

    def enable_cvtk_checking(self):
        # vars
        croco_build = self.croco_build
        variant_name = self.variant_name
        cvtk_ref_variant_name = self.config.variant_ref_name

        # enable what we need
        croco_build.cppdef_h_set_key("CVTK_DEBUG", True)

        # except for variant we enable CVTK_DEBUG_READ
        if variant_name == cvtk_ref_variant_name and not self.restarted:
            croco_build.cppdef_h_set_key("CVTK_DEBUG_WRITE", True)
        else:
            croco_build.cppdef_h_set_key("CVTK_DEBUG_READ", True)

        if self.config.restart:
            croco_build.cppdef_h_set_key("CVTK_DEBUG_PERFRST", True)

    def build(self, extra_info: str = "", force_rebuild: bool = False):
        build_error = False
        build_error_details = None
        if self.config.continue_on_error:
            try:
                self.build_internal(extra_info, force_rebuild)
            except Exception as e:
                Messaging.step_error("Fail to build !")
                build_error = True
                build_error_details = e

        else:
            self.build_internal(extra_info, force_rebuild)

        if build_error:
            self.config.report.report_status(
                self.case_name,
                self.variant_name,
                self.restarted,
                "build",
                False,
                str(build_error_details),
            )
        else:
            self.config.report.report_status(
                self.case_name, self.variant_name, self.restarted, "build", True
            )
        # copy log file in result dir
        if os.path.exists(os.path.join(self.dirname, "jobcomp.log")):
            os.makedirs(self.dirname_result, exist_ok=True)
            shutil.copyfile(
                os.path.join(self.dirname, "jobcomp.log"),
                os.path.join(self.dirname_result, "jobcomp.log"),
            )

    def build_internal(self, extra_info: str = "", force_rebuild: bool = False):
        # display
        Messaging.section(f"Building CROCO - {self.full_name}{extra_info}")
        Messaging.step(f"Directory: {self.dirname}")

        # perform steps
        if force_rebuild:
            self.reset()
        elif not force_rebuild and os.path.exists(f"{self.dirname}/croco"):
            Messaging.step("Already built...")
            return

        # effectively built
        self.configure()
        self.setup_case()
        self.setup_variant()

        # some specific handling
        Messaging.step("Special command line configs...")
        if self.config.cvtk:
            self.enable_cvtk_checking()

        # compile
        self.compile()

    def symlink_all_cvtk_ref_files(self):
        # vars
        case_name = self.case_name
        cvtk_ref_variant_name = self.config.variant_ref_name

        # refdir
        ref_rundir = self.calc_rundir(cvtk_ref_variant_name, case_name, False)
        refdir = os.path.join(ref_rundir, "check_file_*")

        # debug_infos
        extra_files = [f"{ref_rundir}/debug_infos"]

        # link all
        for file in glob.glob(refdir) + extra_files:
            if not os.path.exists(os.path.basename(file)):
                os.symlink(file, os.path.basename(file))

    def run(self, extra_info: str = ""):
        # display
        Messaging.section(f"Running CROCO - {self.full_name}{extra_info}")
        Messaging.step(f"Directory: {self.dirname}")

        # extract some vars
        command_prefix = self.variant["command_prefix"]
        environ = self.variant.get("environ", {}).copy()
        dirname = self.dirname
        runs = self.config.runs
        host_tuning = self.config.host["tuning"]
        cvtk = self.config.cvtk
        is_cvtk_ref = (
            self.variant_name == self.config.variant_ref_name and not self.restarted
        )
        restart = self.restarted

        # load tuning env & override if needed
        for key, value in host_tuning["environ"].items():
            environ[key] = value

        # apply vars
        command_prefix = apply_vars_in_str(
            command_prefix, {"case": self.case, "tuning": host_tuning}
        )

        # build end
        env_line = ""
        for var, value in environ.items():
            env_line += f'{var}="{value}" '

        # Coupled components run alongside croco in the same MPI job (MPMD),
        # one extra "-np <tasks> ./<exe>" group per component.
        components_suffix = "".join(
            " : -np %d ./%s" % (comp["tasks"], comp["exe"])
            for comp in self.case.get("components", {}).values()
        )

        # XIOS runs with using_server=true (see XIOS/iodef.xml_croco_xios),
        # so it needs its own xios_server.exe ranks launched alongside croco
        # in the same MPI job (MPMD, see XIOS/xios_launch.file) rather than
        # as a plain extra command.
        xios_suffix = ""
        if self.croco_build.cppdef_h_is_defined("XIOS"):
            xios_server_tasks = self.case.get("xios_server_tasks", 1)
            xios_suffix = " : -np %d ./xios_server.exe" % xios_server_tasks

        extra_suffix = components_suffix + xios_suffix

        # build command and run
        command = "%s ../../../scripts/correct_end.sh %s ./croco %s%s" % (
            env_line,
            command_prefix,
            self.croco_nmlfile,
            extra_suffix,
        )
        command = command.rstrip()
        if restart:
            command_rst = "%s ../../../scripts/correct_end.sh %s ./croco %s%s" % (
                env_line,
                command_prefix,
                "%s_rst" % self.croco_nmlfile,
                extra_suffix,
            )
            command_rst = command_rst.rstrip()
            # execute twice one without restart and one with
            command = "%s && %s" % (
                command.replace("../../../scripts/correct_end.sh", "").strip(),
                command_rst,
            )

        with move_in_dir(dirname):
            # link ref files
            if cvtk and not is_cvtk_ref:
                self.symlink_all_cvtk_ref_files()

            # run
            if self.config.continue_on_error:
                try:
                    result = run_hyperfine(
                        command,
                        logfilename="croco.log",
                        runs=runs,
                        verbose=self.config.verbose,
                    )
                except Exception as e:
                    Messaging.step_error("Error while running...")
                    result = {
                        "results": [
                            {
                                "command": command,
                                "mean": 0,
                                "median": 0,
                                "stddev": 0,
                                "min": 0,
                                "max": 0,
                                "times": [0],
                            }
                        ],
                        "error": str(e),
                    }
            else:
                result = run_hyperfine(
                    command,
                    logfilename="croco.log",
                    runs=runs,
                    verbose=self.config.verbose,
                )

        # status
        if "error" in result:
            self.config.report.report_status(
                self.case_name,
                self.variant_name,
                self.restarted,
                "run",
                False,
                result["error"],
            )
        else:
            self.config.report.report_status(
                self.case_name, self.variant_name, self.restarted, "run", True
            )

        # calc output
        os.makedirs(self.dirname_result, exist_ok=True)
        output_filename = f"{self.dirname_result}/result-{self.full_name}.json"

        # add some infos
        result["name"] = self.full_name
        result["original_path"] = output_filename
        result["hostname"] = platform.node()
        result["selected_host_config"] = self.config.use_host_config
        result["run_config"] = {
            "host": self.config.host,
            "case": self.case,
            "variant": self.variant,
        }

        # dump results
        with open(output_filename, "w+") as fp:
            json.dump(result, fp=fp, indent="\t")

        # copy log file in result dir
        for iteration in range(runs):
            logfilename = "croco_%i.log" % (iteration + 1)
            if os.path.exists(os.path.join(self.dirname, logfilename)):
                shutil.copyfile(
                    os.path.join(self.dirname, logfilename),
                    os.path.join(self.dirname_result, logfilename),
                )

    def apply_patches(self, patches):
        # loop
        with move_in_dir(self.dirname):
            for file, changes in patches.items():
                # convert to list if needed
                if isinstance(changes, dict):
                    changes = [changes]

                # loop on all changes
                for change in changes:
                    patch_lines(file, [change])

    def apply_debug_patches(self):
        filename_nml = self.croco_nmlfile
        self.change_nml(filename_nml, "croco_history", "nwrt", 1)
        self.change_nml(filename_nml, "croco_diagnostics_ts", "nwrtdia", 1)
        self.change_nml(filename_nml, "croco_diagnosticsm", "nwrtdiam", 1)

        self.change_nml(filename_nml, "croco_diags_ek", "nwrtdiags_ek", 1)
        self.change_nml(filename_nml, "croco_diags_vrt", "nwrtdiags_vrt", 1)
        self.change_nml(filename_nml, "croco_diags_pv", "nwrtdiags_pv", 1)
        self.change_nml(filename_nml, "croco_averages", "navg", 3)
        self.change_nml(filename_nml, "croco_diag_avg", "nwrtdia_avg", 3)
        self.change_nml(filename_nml, "croco_diagM_avg", "nwrtdiaM_avg", 3)
        self.change_nml(filename_nml, "croco_diags_ek_avg", "nwrtdiags_ek_avg", 3)
        self.change_nml(filename_nml, "croco_diags_vrt_avg", "nwrtdiags_vrt_avg", 3)
        self.change_nml(filename_nml, "croco_diags_pv_avg", "nwrtdiags_pv_avg", 3)
        self.change_nml(filename_nml, "croco_diags_eddy_avg", "nwrtdiags_eddy_avg", 3)

        # end_date drives ntimes (computed at runtime)
        self.change_nml_end_date(filename_nml, 6)

    def apply_restart_patches(self):
        filename_nml = self.croco_nmlfile

        # for all case (write/read), put ldefhis to F
        self.change_nml(filename_nml, "croco_history", "ldefhis", False)
        # only for history for now... 
        # T needed for avg and diag 
        # because it is not the same behavior as history file

        if self.restarted:
            # prepare 2 files for the restarted run
            full_filename_nml = os.path.join(self.dirname, filename_nml)
            filename_nml_rst = filename_nml + "_rst"
            full_filename_nml_rst = os.path.join(self.dirname, filename_nml_rst)
            shutil.copy(full_filename_nml, full_filename_nml_rst)
            file_nc_rst = "croco_restart.nc"

            # first run with filename
            self.change_nml(filename_nml, "croco_restart", "nrst", 3)
            self.change_nml(filename_nml, "croco_restart", "nrpfrst", 0)
            self.change_nml(filename_nml, "croco_restart", "rstname", file_nc_rst)
            # end_date drives ntimes (computed at runtime)
            self.change_nml_end_date(filename_nml, 3)

            # second run with filename_rst
            self.change_nml(filename_nml_rst , "croco_initial", "nrrec", 2)
            self.change_nml(filename_nml_rst , "croco_initial", "ininame", file_nc_rst)
            # no need to change end_date for filename_rst

            # MUSTANG keeps its own sediment bed init, separate from the
            # hydro ininame/nrrec above: patch it too so the restarted leg
            # reads the sediment bed back from the restart file instead of
            # re-doing the uniform init
            if self.croco_build.cppdef_h_is_defined("MUSTANG"):
                self.apply_mustang_restart_patch(filename_nml_rst, file_nc_rst)

            # LAGRANGIAN/FOIL keep their own particle restart files,
            # separate from the hydro ininame/nrrec above: patch them too
            # so the restarted leg reads particle trajectories back from
            # each NetCDF patch's own output file instead of re-releasing
            # them from the case's init
            if self.croco_build.cppdef_h_is_defined("LAGRANGIAN"):
                self.apply_lagrangian_restart_patch(filename_nml_rst)

    def apply_mustang_restart_patch(self, filename_nml_rst, file_nc_rst):
        """Make the restarted leg read the MUSTANG sediment bed from the
        restart file instead of re-applying the case's init.

        The ocean nml and its _rst copy originally point at the same
        MUSTANG param file (sedname_must), so this duplicates that file for
        the _rst leg and switches it to l_unised=False / filrepsed pointing
        at the restart file produced by the first leg.
        """
        full_filename_nml_rst = os.path.join(self.dirname, filename_nml_rst)
        nml_rst = f90nml.read(full_filename_nml_rst)
        sedname_must = nml_rst.get("croco_sediments_mustang", {}).get("sedname_must")
        if not sedname_must:
            return
        sedname_must_base, sedname_must_ext = os.path.splitext(sedname_must)
        sedname_must_rst = f"{sedname_must_base}_rst{sedname_must_ext}"

        shutil.copy(
            os.path.join(self.dirname, sedname_must),
            os.path.join(self.dirname, sedname_must_rst),
        )
        self.change_nml(sedname_must_rst, "namsedim_init", "l_unised", False)
        self.change_nml(sedname_must_rst, "namsedim_init", "filrepsed", file_nc_rst)
        self.change_nml(
            filename_nml_rst, "croco_sediments_mustang", "sedname_must", sedname_must_rst
        )

    def apply_lagrangian_restart_patch(self, filename_nml_rst):
        """Make the restarted leg read Lagrangian/FOIL particle state back
        from the output file each NetCDF patch produced in leg 1, instead
        of re-releasing particles from the case's init file.

        lagrangian_restart is only supported for NetCDF-type (type 3)
        patches (see LAGRANGIAN/lagr_trajinitsave.F90), so this only
        applies to cases whose patch-definition file holds NetCDF patches
        only; each such patch's output file (filetrajout) and input file
        (filetrajin) are both already declared in that file, so they are
        read back from it rather than repeated in the case config.
        """
        full_filename_nml_rst = os.path.join(self.dirname, filename_nml_rst)
        nml_rst = f90nml.read(full_filename_nml_rst)
        lagrangianname = nml_rst.get("croco_lagrangian", {}).get("lagrangianname")
        if not lagrangianname:
            return
        lagrangianname_base, lagrangianname_ext = os.path.splitext(lagrangianname)
        lagrangianname_rst = f"{lagrangianname_base}_rst{lagrangianname_ext}"

        shutil.copy(
            os.path.join(self.dirname, lagrangianname),
            os.path.join(self.dirname, lagrangianname_rst),
        )
        patch_lines(
            os.path.join(self.dirname, lagrangianname_rst),
            [{
                "mode": "replace",
                "what": "lagrangian_restart = .false. /",
                "by": "lagrangian_restart = .true. /",
                "descr": "Set lagrangian_restart to .true. for the restarted leg",
            }],
        )
        self.change_nml(
            filename_nml_rst, "croco_lagrangian", "lagrangianname", lagrangianname_rst
        )

        file_patch = self.read_namtraj_file_patch(
            os.path.join(self.dirname, lagrangianname_rst)
        )
        file_patch_base, file_patch_ext = os.path.splitext(file_patch)
        file_patch_rst = f"{file_patch_base}_rst{file_patch_ext}"

        shutil.copy(
            os.path.join(self.dirname, file_patch),
            os.path.join(self.dirname, file_patch_rst),
        )
        self.swap_netcdf_patch_restart_inputs(os.path.join(self.dirname, file_patch_rst))
        patch_lines(
            os.path.join(self.dirname, lagrangianname_rst),
            [{
                "mode": "replace",
                "what": f'file_patch = "{file_patch}"',
                "by": f'file_patch = "{file_patch_rst}"',
                "descr": "Point the restarted leg at its own copy of the patch-definition file",
            }],
        )

    @staticmethod
    def read_namtraj_file_patch(paralag_path):
        """Extract file_patch from a &namtraj Lagrangian param file.

        That file mixes ':'-prefixed free comments with real namelist
        groups in a way f90nml does not parse (it reads back an empty
        Namelist), so file_patch is pulled out with a plain regex instead.
        """
        with open(paralag_path, "r", encoding="utf-8") as f:
            content = f.read()
        match = re.search(r'file_patch\s*=\s*"([^"]+)"', content)
        if not match:
            raise Exception(f"Could not find file_patch in {paralag_path}")
        return match.group(1)

    @staticmethod
    def swap_netcdf_patch_restart_inputs(patch_dat_path):
        """Point every NetCDF (type 3) patch's input file at its own output
        file, in place, so a restarted leg reads particle (and, for FOIL,
        DEB) state back from what leg 1 itself produced instead of the
        original release file.

        Both fields are already declared per patch in the file (the output
        file tagged "(filetrajout)", the input file "(filetrajin)"), in
        that order, so they are read back from it rather than repeated in
        the case config.
        """
        with open(patch_dat_path, "r", encoding="utf-8") as f:
            content = f.read()
        outputs = re.findall(r"^\s*(\S+)\s*,\|.*\(filetrajout\)", content, re.MULTILINE)
        inputs = re.findall(r"^\s*(\S+)\s*,\|.*\(filetrajin\)", content, re.MULTILINE)
        if len(outputs) != len(inputs):
            raise Exception(
                f"Found {len(outputs)} filetrajout and {len(inputs)} filetrajin "
                f"fields in {patch_dat_path}: expected one of each per NetCDF patch."
            )
        for output_file, input_file in zip(outputs, inputs):
            content = content.replace(input_file, output_file)
        with open(patch_dat_path, "w", encoding="utf-8") as f:
            f.write(content)

    def change_nml_end_date(self, filename, ntimes):
        full_filename = os.path.join(self.dirname, filename)
        nml = f90nml.read(full_filename)
        if "croco_calendar" in nml:
            dt = nml["croco_time_stepping"]["dt"]
            duration = dt * ntimes
            datetime_start = parse_datetime(nml["croco_calendar"]["start_date"])
            datetime_end = datetime_start + timedelta(seconds=duration)
            if datetime_end.microsecond:
                end_date = datetime_end.strftime("%Y-%m-%d %H:%M:%S.%f")
            else:
                end_date = datetime_end.strftime("%Y-%m-%d %H:%M:%S")
            self.change_nml(filename, "croco_calendar", "end_date", end_date)

    def change_nml(self, filename, nml_section_name, nml_param_name, values):
        """Change value in a CROCO namelist file."""
        full_filename = os.path.join(self.dirname, filename)
        Messaging.step(
            f"Patching {full_filename} [ Set {nml_section_name}/{nml_param_name} to {values} ]"
        )
        nml = f90nml.read(full_filename)
        nml.setdefault(nml_section_name, f90nml.Namelist())
        nml[nml_section_name][nml_param_name] = values
        nml.write(full_filename, force=True)

    def setup_case(self):
        # apply the case paches
        case_name = self.case_name

        Messaging.step(f"Apply case config : {case_name}")
        patches = self.case.get("patches", {})
        self.apply_patches(patches)

        if self.config.debug or self.config.restart:
            Messaging.step("Reduce number of time steps")
            self.apply_debug_patches()

        if self.config.restart:
            Messaging.step("Prepare files for restarted run")
            self.apply_restart_patches()

    def setup_variant(self):
        # apply the case paches
        variant_name = self.variant_name
        patches = self.variant.get("patches", {})

        # display
        Messaging.step(f"Apply variant config : {variant_name}")
        self.apply_patches(patches)

    def check_one_file_from_seq_ref(self, filename: str) -> None:
        # extract vars
        case_name = self.case_name
        dirname = self.dirname
        variant_ref_name = self.config.variant_ref_name
        Messaging.step(f"Checking {case_name} / {filename}")
        seq_dir = self.calc_rundir(variant_ref_name, case_name, False)
        seq_file = os.path.join(seq_dir, filename)
        if not os.path.exists(seq_file):
            Messaging.step_error(
                "Reference file does not exist, check you ran reference : %s "
                % variant_ref_name
            )
            raise Exception(
                "Missing '%s', are you sure you ran case '%s' first to get a reference for checks ?"
                % (seq_file, variant_ref_name)
            )

        # compare
        actual_file = f"{dirname}/{filename}"
        compare_netcdf_files(seq_file, actual_file)

    def check_one_file_from_ref_dir(self, filename: str) -> None:
        # vars
        refdir = self.config.use_ref
        case_name = self.case_name
        dirname = self.dirname

        # progress
        Messaging.step(f"Checking {case_name} / {filename} from ref={refdir}")

        # error
        ref_file = f"{refdir}/{case_name}/{filename}"
        if not os.path.exists(ref_file):
            Messaging.step_error(
                "Reference file does not exist, check your reference directory : %s "
                % refdir
            )
            raise Exception(
                "Missing '%s', are you sure you ran case %s in reference directory %s ?"
                % (ref_file, case_name, refdir)
            )

        # compare
        actual_file = f"{dirname}/{filename}"
        compare_netcdf_files(ref_file, actual_file)

    def check_one_file(self, filename: str):
        # compare
        if self.config.continue_on_error:
            try:
                self.check_one_file_internal(filename)
            except Exception as e:
                Messaging.step_error("Comparison failure !")
                Messaging.step_error(f"With error: {e}")
                self.config.report.report_status(
                    self.case_name,
                    self.variant_name,
                    self.restarted,
                    "check",
                    False,
                    str(e),
                )
                return
        else:
            self.check_one_file_internal(filename)

        # report
        self.config.report.report_status(
            self.case_name, self.variant_name, self.restarted, "check", True
        )

    def check_one_file_internal(self, filename: str):
        # vars
        refdir = self.config.use_ref

        # swtich
        if refdir:
            self.check_one_file_from_ref_dir(filename)
        else:
            self.check_one_file_from_seq_ref(filename)

    def check(self):
        if (
            not self.config.use_ref
            and self.variant_name == self.config.variant_ref_name
            and not self.restarted
        ):
            Messaging.step(f"Checking skiped for '{self.config.variant_ref_name}'")
            return
        else:
            for filename in self.case["check_outputs"]:
                self.check_one_file(filename)

    def copy_case_files(self):
        """
        Copy in the builddir the files of the case TEST_CASES directory:
        the namelist and the input files it names (without path), as
        create_config.bash -c does. Symlinks are copied as files.
        """
        Messaging.step(f"Copying files of {self.croco_case_dir}")
        for name in sorted(os.listdir(self.croco_case_dir)):
            src = os.path.join(self.croco_case_dir, name)
            if os.path.isfile(src):
                shutil.copyfile(src, os.path.join(self.dirname, name))

    def plotphy(self):
        dirname = self.dirname
        full_name = self.full_name
        result_dir = self.dirname_result

        if "plotphy" in self.case:
            if "plotphy_script" in self.case["plotphy"]:
                # path in the CROCO sources (TEST_CASES is not copied)
                self.plot_diag_script = os.path.join(
                    self.config.croco_source_dir,
                    self.case["plotphy"]["plotphy_script"],
                )
                Messaging.step(f"Plotting {full_name}")

                filename = self.case["plotphy"]["plotphy_script_input"]
                actual_file = f"{dirname}/{filename}"

                command = [
                    self.plot_diag_script,
                    "--no-show",
                    "--makepng",
                    "--file",
                    actual_file,
                    "--output-dir",
                    result_dir,
                ]

                # Handle options in plot script command
                script_options = ""  # default = no options
                if "plotphy_script_options" in self.case["plotphy"]:
                    script_options = self.case["plotphy"]["plotphy_script_options"]
                if script_options:
                    command.extend(script_options.split())

                env = os.environ.copy()
                tc_path = os.path.join(self.config.croco_source_dir, "TEST_CASES")
                env["PYTHONPATH"] = tc_path + (":" + env["PYTHONPATH"] if "PYTHONPATH" in env else "")

                try:
                    subprocess.run(command, check=True, env=env)  # Exécute la commande
                    Messaging.step(
                        "Successfully executed %s with arguments --no-show --makepng"
                        % self.plot_diag_script
                    )
                    # report
                    self.config.report.report_status(
                        self.case_name,
                        self.variant_name,
                        self.restarted,
                        "plotphy",
                        True,
                    )
                except subprocess.CalledProcessError as e:
                    Messaging.step_error(
                        f"Error during execution of {self.plot_diag_script}: {e}"
                    )
                    self.config.report.report_status(
                        self.case_name,
                        self.variant_name,
                        self.restarted,
                        "plotphy",
                        False,
                        str(e),
                    )

            else:
                Messaging.step("No Plotting script provided")
        else:
            Messaging.step("Plotphy not available for this case")

    def plotraw(self, anim: bool = False):
        # vars
        dirname = self.dirname
        full_name = self.full_name
        result_dir = self.dirname_result

        # loop each
        for filename in self.case["check_outputs"]:
            actual_file = f"{dirname}/{filename}"
            dump_in_file = f"{result_dir}/plotraw/"
            if anim:
                Messaging.step(f"Drawing plotraw-anim {full_name} / {filename}")
            else:
                Messaging.step(f"Drawing plotraw {full_name} / {filename}")
            raw_drawer = RawDrawer(actual_file, self.config, self.case_name)
            if anim:
                raw_drawer.plot_all_variables_animation(dump_in_file)
            else:
                raw_drawer.plot_all_variables(dump_in_file)

    def make_ref(self):
        # extract vars
        variant_ref_name = self.config.variant_ref_name
        refdir = self.config.build_ref
        case_name = self.case_name
        dirname = self.dirname
        patches_and_keys = {
            "case": {
                "patches": self.case.get("patches", {}),
                "keys": self.case.get("keys", {}),
            },
            "variant": {
                "patches": self.variant.get("patches", {}),
                "keys": self.variant.get("keys", {}),
            },
        }

        # check
        assert refdir

        # progress
        Messaging.step(f"Storing ref {case_name} into ref={refdir}")

        # we create only for seq
        if self.variant_name != variant_ref_name:
            return

        # create dir (pre_checks already guarded against overwrite without --force-ref)
        refdir_case = f"{refdir}/{case_name}"
        if os.path.isdir(refdir_case):
            Messaging.step(f"--force-ref set: overwriting existing ref {refdir_case}")
        os.makedirs(refdir_case, exist_ok=True)

        # copy the files there
        for filename in self.case["check_outputs"]:
            orig_path = f"{dirname}/{filename}"
            dest_path = f"{refdir_case}/{filename}"
            os.makedirs(os.path.dirname(dest_path), exist_ok=True)
            Messaging.step(f"Storing file {case_name} / {filename}")
            shutil.copyfile(orig_path, dest_path)

        # also copy the config
        self.croco_build.copy_config(refdir_case, case_name, patches_and_keys)

        # add the case namelist file
        nml_file = self.croco_nmlfile
        nml_dest_path = f"{refdir}/{case_name}/{nml_file}"
        os.makedirs(os.path.dirname(nml_dest_path), exist_ok=True)
        shutil.copyfile(f"{dirname}/{nml_file}", nml_dest_path)

        # dump case info
        with open(f"{refdir}/{case_name}/case.json", "w+") as fp:
            json.dump(self.case, fp, indent="\t")

        # dump git info
        with open(f"{refdir}/{case_name}/git.log", "w+") as fp:
            fp.write(
                subprocess.getoutput(
                    "git log HEAD~1..HEAD 2>/dev/null || echo 'No git !'"
                )
                + "\n"
            )

        # copy plotphy PNGs so the HTML report can compare against them.
        # Clean the destination first so stale PNGs from a previous ref don't linger.
        png_dest_dir = f"{refdir}/{case_name}"
        if os.path.isdir(png_dest_dir):
            for old_png in glob.glob(os.path.join(png_dest_dir, "*.png")):
                os.remove(old_png)
        os.makedirs(png_dest_dir, exist_ok=True)
        png_src_dir = self.dirname_result
        png_files = glob.glob(os.path.join(png_src_dir, "*.png"))
        if png_files:
            for png in png_files:
                shutil.copyfile(png, os.path.join(png_dest_dir, os.path.basename(png)))
                Messaging.step(f"Storing plot {os.path.basename(png)} into ref")
