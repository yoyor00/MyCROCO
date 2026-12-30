##########################################################
#  CROCO build system, under CeCILL-C
#  From Sébastien Valat (INRIA & LJK) - 2023
#  CROCO website : http://www.croco-ocean.org
##########################################################

##########################################################
# python
import os
import re
import shlex
import argparse
import shutil
import json

# internal
from ..helpers import Messaging, patch_lines, move_in_dir, run_shell_command, normalize_line
from .setup import AbstractCrocoSetup
from ..config import Config


##########################################################
class JobcompCrocoConfig:
    """
    In the old croco there is several tricks to setup OpenMP.....
    We agregate here them to keep OldCrocoSetup readable.
    """

    def __init__(self, builddir: str):
        """Initialise the cppdefs/param.h configuration helper.

        Args:
            builddir: Directory containing the generated build files
                (``cppdefs.h`` and ``param.h``).
        """
        self.builddir = builddir

    def cppdef_h_set_key(self, key_name: str, status: bool, value=None):
        """Force enabling or disabling a key in ``cppdefs.h``.

        Args:
            key_name: Name of the preprocessor key.
            status: True to ``# define`` the key, False to ``# undef`` it.
            value: Optional integer value written as ``# define KEY VALUE``
                (for example ``MPI_OLS_2D_MAX_ADD_LAYERS``). Only integers
                are supported because a C preprocessor key cannot hold a
                string.

        Note:
            It is necessary to put ``# undef`` before ``# define`` as some
            keys can already be defined.
        """
        # caution here, the space in '# define' is required due to croco tricks
        # do not remove it or it behave strangely
        if status:
            status_tochange = "undef"
            status_wanted = "define"
        else:
            status_tochange = "define"
            status_wanted = "undef"

        # A value defines the key as `# define KEY VALUE`, which the
        # overlapping Schwarz (OLS) capacity needs, e.g.
        # `MPI_OLS_2D_MAX_ADD_LAYERS`. Only integers are supported: the C
        # preprocessor cannot define a string key.
        wanted_line = f"# {status_wanted} {key_name}"
        if value is not None:
            if not re.fullmatch(r"-?[0-9]+", str(value)):
                raise ValueError(
                    f"Cpp key '{key_name}' has the value '{value}', but only integer "
                    "values can be defined (`# define KEY VALUE`)"
                )
            wanted_line += f" {value}"

        cppdefs_path = os.path.join(self.builddir, "cppdefs.h")

        # Check whether the key is mentioned at all (in either state)
        # already, so we know whether the replace-rule below will actually
        # do anything or whether we need to insert a fresh line instead -
        # silently doing neither would leave the key unset.
        with open(cppdefs_path, "r", encoding="utf-8") as f:
            existing_lines = f.readlines()
        key_exists = any(
            normalize_line(line) in (f"# define {key_name}", f"# undef {key_name}")
            for line in existing_lines
        )

        if key_exists:
            # Change the existing status to match the wanted one, wherever
            # the key currently is.
            rules = [
                {
                    "mode": "replace",
                    "what": f"# {status_tochange} {key_name}",
                    "by": wanted_line,
                    "descr": f"Set {key_name} to {status}",
                }
            ]
            patch_lines(cppdefs_path, rules)
            return

        # cppdefs.h is always a pre-resolved, single-case file (no "#elif
        # defined <CASE>" block to anchor on, but also no other case in the
        # file to accidentally affect) - insert the missing key at begining
        rules = [
            {
                "mode": "insert-at-begin",
                "insert": wanted_line,
                "descr": f"Add missing key {key_name} = {status}",
            }
        ]
        patch_lines(cppdefs_path, rules)

    def cppdef_h_is_defined(self, key_name: str) -> bool:
        """Check whether a key is currently defined in ``cppdefs.h``.

        Args:
            key_name: Name of the preprocessor key to inspect.

        Returns:
            True if the key is currently ``# define``d, False if it is
            ``# undef``d or absent.
        """
        cppdefs_path = os.path.join(self.builddir, "cppdefs.h")
        with open(cppdefs_path, "r", encoding="utf-8") as f:
            lines = f.readlines()
        pattern = re.compile(rf"^#\s*define\s+{re.escape(key_name)}\b")
        return any(pattern.match(normalize_line(line)) for line in lines)

    def param_h_configure_openmp_split(self, splitting: str):
        """
        Configure the OpenMP splitting in param.h
        """
        # split
        dims = splitting.split("x")
        assert len(dims) == 2

        # extrat
        np_x = int(dims[0])
        np_eta = int(dims[1])
        threads = np_x * np_eta

        # build the patching rule
        rules = [
            {
                "mode": "replace",
                "what": "      integer, parameter :: NPP = 4",
                "by": f"      integer, parameter :: NPP = {threads}",
                "descr": f"Set OPENMP threads = {threads}",
            }
        ]

        # apply
        patch_lines(os.path.join(self.builddir, "param.h"), rules)

        # build the patching rule
        rules = [
            {
                "mode": "replace",
                "what": "      integer, parameter :: NSUB_X = 1 ",
                "by": f"      integer, parameter :: NSUB_X = {np_x}",
                "descr": f"Set OPENMP splitting : {splitting} : ranks={threads}, NSUB_X={np_x}",
            },
            {
                "mode": "replace",
                "what": "      integer, parameter :: NSUB_E = NPP",
                "by": f"      integer, parameter :: NSUB_E = {np_eta}",
                "descr": f"Set OPENMP splitting : {splitting} : ranks={threads}, NSUB_E={np_eta}",
            }
        ]

        # apply
        patch_lines(os.path.join(self.builddir, "param.h"), rules)

    def param_h_configure_mpi_split(self, splitting: str):
        """
        Configure the MPI domain splitting and usable number of ranks.

        Parameters
        ----------
        splitting: str
            Splitting under the form of 2x8 as used for the CMake scripts.
        """
        # split
        dims = splitting.split("x")
        assert len(dims) == 2

        # extrat
        np_x = int(dims[0])
        np_eta = int(dims[1])
        ranks = np_x * np_eta

        # build rule
        rules = [
            {
                "mode": "replace",
                "what": "      integer, parameter :: NP_XI = 1",
                "by": f"      integer, parameter :: NP_XI = {np_x}",
                "descr": f"Set MPI splitting : {splitting} : ranks={ranks}, np_xi={np_x}",
            },
            {
                "mode": "replace",
                "what": "      integer, parameter :: NP_ETA = 4",
                "by": f"      integer, parameter :: NP_ETA = {np_eta}",
                "descr": f"Set MPI splitting : {splitting} : ranks={ranks}, np_eta={np_eta}",
            }
        ]

        # apply
        patch_lines(os.path.join(self.builddir, "param.h"), rules)


##########################################################
class JobcompCrocoSetup(AbstractCrocoSetup):
    """
    Implement configure wrapping of old croco build system to be able to also
    use bench on the master branch of croco.
    """

    def __init__(self, config: Config, builddir: str, tuning_familly: str):
        super().__init__(config, builddir)
        self.croco_config = JobcompCrocoConfig(
            builddir,
        )
        self.tuning_familly = tuning_familly
        self.fflags = ""
        self.fc = "gfortran"
        self.mpif90 = "mpif90"
        self.xios_dir = ""

    def set_xios_dir(self, xios_dir: str) -> None:
        """
        Set the XIOS install (containing lib/libxios.a, inc/,
        bin/xios_server.exe) jobcomp should link CROCO against, passed as
        jobcomp's --xios-dir at build time.
        """
        self.xios_dir = xios_dir

    @staticmethod
    def convert_arg_for_argparse(arg_string: str) -> list:
        """
        Splits the arguments to get them as a list of args to
        be passed to argparser.

        Note: We need to reshape a bit, because the configure script
              is using `--with-xxx=value`, where argparse want with space :
              `--with-xxx value`.
        """

        # make splitting by keeping the spaces protected by "" or '' as in shell.
        basic_list = shlex.split(arg_string)

        # need to make vars (FC=gfortran) close together because argparse don't
        # like to have them mixed with options
        tmp_opts = []
        tmp_vars = []

        # pass over the args
        for entry in basic_list:
            # need to split --with-xxx=value => ['--with-xxx', 'value']
            if entry.startswith("--") and "=" in entry:
                # add a fix to avoid -key to be parse add a new argument rather than a value
                if entry.split("=", maxsplit=1)[1][0] == "-":
                    tmp_opts.append(entry.split("=", maxsplit=1)[0])
                    tmp_opts.append("," + entry.split("=", maxsplit=1)[1])
                else:
                    tmp_opts += entry.split("=", maxsplit=1)
            elif entry.startswith("-"):
                # A bare flag (--with-bit-identical-run) is an option, not a
                # variable: keeping it in the variable list puts it before the
                # remaining VARS, and argparse then stops collecting them there
                # ('unrecognized arguments: FC=nvfortran').
                tmp_opts.append(entry)
            else:
                tmp_vars.append(entry)

        # fuse again vars + args
        return tmp_vars[1:] + tmp_opts

    def cppdef_h_set_mpi(self, status: bool):
        """
        Enable of disable MPI
        """
        self.croco_config.cppdef_h_set_key("MPI", status)

    def cppdef_h_set_openmp(self, status: bool):
        """
        Enable of disable OpenMP
        """
        self.croco_config.cppdef_h_set_key("OPENMP", status)

    def cppdef_h_enable_openacc(self, status: bool):
        """
        Enable OPENACC
        """
        self.croco_config.cppdef_h_set_key("OPENACC", status)

    def cppdef_h_enable_openacc_psyclone(self, status: bool):
        """
        Enable OPENACC_PSYCLONE
        """
        self.croco_config.cppdef_h_set_key("OPENACC_PSYCLONE", status)

    def cppdef_h_set_key(self, key: str, status: bool, value=None) -> None:
        """Set a cpp key, optionally with an integer value.

        Args:
            key: Name of the preprocessor key.
            status: True to define the key, False to undefine it.
            value: Optional integer value for ``# define KEY VALUE``.
        """
        self.croco_config.cppdef_h_set_key(key, status, value)

    def cppdef_h_is_defined(self, key: str) -> bool:
        """
        Check whether a cpp key is currently defined
        """
        return self.croco_config.cppdef_h_is_defined(key)

    def handle_variables(self, arg_vars: list, extra_vars: dict) -> dict:
        """
        Apply to ops required when getting some variables on the command line.

        Currently consider (exemple of values):
         - FC=gfortran : underlying compiler family, selects jobcomp's
           --fc (which picks the FFLAGS/CPP branch).
         - MPIF90=mpif90 : MPI compiler wrapper actually invoked to
           compile/link, selects jobcomp's --mpif90. Only meaningful for
           MPI variants.
         - FFLAGS=-march=native
        """
        vars = {}
        self.fflags = ""
        for entry in arg_vars:
            # split name & value
            fields = entry.split("=", maxsplit=1)

            # extract
            var_name = fields[0]
            var_value = fields[1]

            # append extra
            if var_name in extra_vars:
                var_value += " " + " ".join(extra_vars[var_name])

            # store if we want to use latter
            vars[var_name] = var_value

            # apply vars
            if var_name == "FFLAGS":
                self.fflags = self.fflags + " " + var_value
            elif var_name == "FC":
                self.fc = var_value
            elif var_name == "MPIF90":
                self.mpif90 = var_value
            else:
                raise Exception(f"Unsupported variable : {entry}")

        # ok
        return vars

    def emulate_cmd_line_parse_args(self, args: str):
        """
        Convert the original CMake + configure semantic in the old one.

        Note: This might permit to one day use this script as a configure to
              be added in the old CROCO.
        """

        # convert conventional configure agument way (with --xxx=v => -xxx v)
        args = self.convert_arg_for_argparse(args)

        # build parser
        parser = argparse.ArgumentParser(
            prog="croco_configure",
            description="A wrapper to amulate the new build API onto the old croco.",
        )

        # add options
        parser.add_argument(
            "--with-case", required=True, help="Select the case to run."
        )
        parser.add_argument(
            "--with-optim",
            required=False,
            help="Select the optimization mode to use.",
            default="seq",
        )
        parser.add_argument(
            "--with-threads",
            required=False,
            help="Select the number of threads.",
            default="4",
        )
        parser.add_argument(
            "--with-splitting",
            required=False,
            help="Select the MPI domain splitting.",
            default="1x4",
        )
        parser.add_argument(
            "--with-bit-identical-run",
            "--with-bit-identical-math",
            dest="with_bit_identical_run",
            required=False,
            action="store_true",
            help="Build with the deterministic pure-Fortran math module "
            "(jobcomp --bit-identical-run), so that a CPU build and a GPU "
            "build of the same model give bit-identical results.",
        )
        parser.add_argument(
            "--with-keys",
            required=False,
            type=str,
            help="Change cppdefs definition",
            default=None,
        )
        parser.add_argument(
            "VARS",
            nargs="*",
            type=str,
            help="Extra variable definitions, like compilers : FC=gfortran, MPIF90=mpif90.",
        )

        # parser
        options = parser.parse_args(args)

        # ok
        return options

    def create_build_dir(self) -> None:
        """
        Create the build directory by calling `create_config.bash` so it copies
        everything.
        """
        # create directory
        with move_in_dir(self.sourcedir):
            # because this !**ù$$m script does not like getting a full path
            rel_path = os.path.relpath(self.builddir)
            run_shell_command(
                f"./create_config.bash -f -n {rel_path}",
                capture=self.config.capture,
            )

    def configure(
        self, args: str, cppdefs_file: str = None, param_file: str = None
    ) -> None:
        """
        Perform the configuration.

        Parameters
        ----------
        args: str
            Arguments on the form normally passed to the
            script which will be translated in what is needed for CROCO.
        cppdefs_file: str
            Optional absolute path to a pre-resolved, single-case cppdefs.h
            to use instead of patching the master cppdefs.h.
        param_file: str
            Same as cppdefs_file, but for param.h.
        """

        Messaging.step(f"jobcomp-configure {args}")

        # get options
        options = self.emulate_cmd_line_parse_args(args)

        # create build dir (copies the master cppdefs.h/param.h as a baseline)
        self.create_build_dir()

        # erase the just-copied master files with the pre-resolved, per-case
        # ones if given, BEFORE any other patch is applied. Since the case is
        # already selected in cppdefs_file, skip the case-selection patch.
        if cppdefs_file is not None:
            Messaging.step(f"Use pre-resolved cppdefs.h : {cppdefs_file}")
            shutil.copyfile(cppdefs_file, os.path.join(self.builddir, "cppdefs.h"))

        if param_file is not None:
            Messaging.step(f"Use pre-resolved param.h : {param_file}")
            shutil.copyfile(param_file, os.path.join(self.builddir, "param.h"))

        # bit-identical run (deterministic math + strict IEEE flags)
        self.bit_identical_run = bool(options.with_bit_identical_run)

        # configure optimization and set flags
        self.configure_optimisation(options)

        # configure keys
        self.configure_keys(options)

        # handle extra variables
        extra_vars = {"FFLAGS": [], "LDFLAGS": []}
        self.handle_variables(options.VARS, extra_vars)

    def configure_optimisation(self, options):
        """Handle the optimisation settings."""
        self.use_openmp = False
        self.use_mpi = False
        self.use_openacc = False
        self.use_openacc_psyclone = False

        if options.with_optim == "seq":
            pass
        elif options.with_optim == "openmp":
            self.use_openmp = True
        elif options.with_optim == "mpi":
            self.use_mpi = True
        elif options.with_optim == "openacc-native":
            self.use_openacc = True
            self.use_openacc_psyclone = False
        elif options.with_optim == "openacc-psyclone":
            self.use_openacc = True
            self.use_openacc_psyclone = True
        elif options.with_optim == "poseidon":
            raise Exception(f"Variant {options.with_optim} not yet supported")
        else:
            raise Exception(
                f"Invalid optimisation mode from commande line : {options.with_optim}"
            )

        self.cppdef_h_set_mpi(self.use_mpi)
        self.cppdef_h_set_openmp(self.use_openmp)
        self.cppdef_h_enable_openacc(self.use_openacc)
        self.cppdef_h_enable_openacc_psyclone(self.use_openacc_psyclone)
        if self.use_openmp:
            self.croco_config.param_h_configure_openmp_split(options.with_splitting)
        if self.use_mpi:
            self.croco_config.param_h_configure_mpi_split(options.with_splitting)

    def configure_keys(self, options):
        """Configure additional keys from ``--with-keys``.

        Args:
            options: Parsed command-line options containing ``with_keys``.

        Notes:
            A key is ``+NAME`` (define), ``-NAME`` (undef) or ``+NAME=VALUE``
            (define with an integer value). The value has to be an integer:
            a C preprocessor key cannot hold a string.
        """
        if options.with_keys is not None:
            # Split the string into individual key-value representations
            keys_list = options.with_keys.split(",")
            for key in keys_list:
                if not (key.startswith("+") or key.startswith("-")):
                    continue
                status = key.startswith("+")
                name, _, value = key[1:].partition("=")
                self.croco_config.cppdef_h_set_key(name, status, value or None)

    def make(self, jobs: int):
        """
        Perform the build with jobcomp.
        """

        # move in dir & call jobcomp
        with move_in_dir(self.builddir):
            run_shell_command(
                "./jobcomp --fc %s --mpif90 %s --fflags '%s' --xios-dir '%s' --jobs %s%s"
                % (
                    self.fc,
                    self.mpif90,
                    self.fflags,
                    self.xios_dir,
                    jobs,
                    " --bit-identical-run" if self.bit_identical_run else "",
                ),
                logfilename="jobcomp.log",
                capture=self.config.capture,
            )

    def copy_config(
        self, refdir_case: str, case_name: str, patches_and_keys: dict
    ) -> None:
        """
        Copy the required config files to pass the case in the reference dir so
        we can possibly also reproduce by hand easily if needed one day
        (outside of BENCH).

        Parameters
        ----------
        refdir_case: str
            The path in which to put the files.
        case_name: str
            Name of the case to know which file to take (possibly).
        patches_and_keys: dict
            The information from the case on what was patched.
        """

        # vars
        builddir = self.builddir

        # create subdir
        put_int = f"{refdir_case}/jobcomp-mode/"
        os.makedirs(put_int, exist_ok=True)

        # copy files from build sys
        to_copy = [
            # keep track of the exact case config being used.
            "cppdefs.h",
            "cppdefs_dev.h",
            "param.h",
        ]

        # copy them
        for file in to_copy:
            shutil.copyfile(f"{builddir}/{file}", f"{put_int}/{file}")

        # write extra
        with open(f"{put_int}/patches-and-keys.json", "w+") as fp:
            json.dump({"case": case_name, "changes": patches_and_keys}, fp)
