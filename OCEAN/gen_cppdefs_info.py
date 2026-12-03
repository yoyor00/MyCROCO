#!/usr/bin/env python3
"""
gen_cppdefs_info.py -- Generate the cppdefs_info Fortran 90 module from the
active CPP keys, resolved by the preprocessor at build time.

Replaces cppcheck.F + check_switches1.F.

Pipeline:
  1. Run `cpp -dM` on cppdefs.h with the same CPP/CPPFLAGS as the build.
     Yields the full set of macros active after preprocessing.
  2. Keep the macros that CROCO itself knows: identifiers found in
     cppdefs.h / cppdefs_dev.h (#ifdef, #ifndef, defined(), #define).
     A value-less toggle is emitted as NAME; a macro whose body carries
     a configuration choice (WJ_GRADP 0.125, SINGLE ...) is emitted as
     NAME=VALUE, so two runs with different weights stay distinguishable.
     Function-like macros (DOLOOP2D(...)) and aliases of another
     identifier (HZR -> Hz, MPI_COMM_WORLD -> ocean_grid_comm) carry no
     configuration choice and are dropped.  System macros (__GNUC__, ...)
     are filtered out.
  3. Collect build information:
       - code version: `git describe --tags --always --dirty` in --srcdir,
         'unknown' if there is no git or no repository;
       - local files: source files from the run directory that jobcomp
         found different from the copy they replace (list given by
         --local-files), with a short md5;
         'unknown' if the list is not available, 'none' if empty.
         A plain `make' without jobcomp sees no list and reports
         'unknown' for both code_version (no .git in a tarball) and
         local_files.
  4. Emit cppdefs_info.F90, a free-form module with:
       - subroutine print_cppdefs  : fills Coptions (NetCDF global
         attribute, see put_global_atts) and prints the active keys
         on stdout
       - code_version, local_files : written as NetCDF global attributes
"""

import argparse
import hashlib
import os
import re
import shlex
import subprocess
import sys

RE_IFDEF = re.compile(r"#\s*if(?:n?def)\s+([A-Za-z_]\w*)")
RE_DEFINED = re.compile(r"defined\s*\(?\s*([A-Za-z_]\w*)")
RE_DEFINE = re.compile(r"#\s*define\s+([A-Za-z_]\w*)")
RE_DEFINE_DECL = re.compile(r"#\s*define\s+([A-Za-z_]\w*)(\([^)]*\))?[ \t]*(.*)$")
RE_ALIAS = re.compile(r"^[A-Za-z_]\w*$")
RE_COMMENT = re.compile(r"/\*.*?\*/", re.S)
RE_LINE_COMMENT = re.compile(r"//[^\n]*")

# When a name is declared several times under different conditions, the
# strongest declaration decides how it is reported.
KIND_RANK = {"alias": 0, "toggle": 1, "value": 2, "function": 3}


def read_whitelist(headers):
    """Extract the CPP identifiers mentioned in the given header files.

    Returns (whitelist, kinds): the names CROCO itself knows, and for the
    ones it declares, the kind of declaration:
      'toggle'   -- #define NAME              (a switch)
      'value'    -- #define NAME <body>       (a switch carrying a value)
      'alias'    -- #define NAME other_name   (portability alias, no choice)
      'function' -- #define NAME(...) ...     (macro function)
    Comments are removed before parsing, so a trailing /* ... */ on a
    value-less define does not turn it into a valued one.
    """
    whitelist = set()
    kinds = {}
    for path in headers:
        try:
            with open(path, encoding="utf-8", errors="replace") as f:
                text = f.read()
        except FileNotFoundError:
            print(
                f"[gen_cppdefs_info] warning: {path} not found, skipped",
                file=sys.stderr,
            )
            continue
        text = RE_LINE_COMMENT.sub("", RE_COMMENT.sub("", text))
        for rx in (RE_IFDEF, RE_DEFINED, RE_DEFINE):
            whitelist.update(rx.findall(text))
        for line in text.splitlines():
            m = RE_DEFINE_DECL.match(line.strip())
            if not m:
                continue
            name, args, body = m.group(1), m.group(2), m.group(3).strip()
            if args:
                kind = "function"
            elif not body:
                kind = "toggle"
            elif RE_ALIAS.match(body):
                kind = "alias"
            else:
                kind = "value"
            if KIND_RANK[kind] > KIND_RANK.get(kinds.get(name), -1):
                kinds[name] = kind
    whitelist = {k for k in whitelist if not (k.startswith("__") and k.endswith("__"))}
    return whitelist, kinds


RE_DEFINE_LINE = re.compile(r"#\s*define\s+([A-Za-z_]\w*)(\([^)]*\))?[ \t]*(.*)$")


def active_flags(cpp, cppflags, includes, cppdefs_h):
    """Run `cpp -dM` and return {macro name: body} for object-like macros.

    The body is '' for a value-less toggle.  Function-like macros carry
    no configuration information and are left out.
    """
    cmd = shlex.split(cpp) + ["-dM", "-E"]
    if cppflags:
        cmd.extend(shlex.split(cppflags))
    cmd.extend("-I" + d for d in includes)
    cmd.append(cppdefs_h)
    try:
        out = subprocess.check_output(cmd, text=True, stderr=subprocess.PIPE)
    except subprocess.CalledProcessError as e:
        print(f"[gen_cppdefs_info] cpp -dM failed:\n{e.stderr}", file=sys.stderr)
        sys.exit(1)
    except OSError as e:
        print(f"[gen_cppdefs_info] cannot run cpp ({cpp}): {e}", file=sys.stderr)
        sys.exit(1)

    flags = {}
    for line in out.splitlines():
        m = RE_DEFINE_LINE.match(line)
        if not m or m.group(2):
            continue
        flags[m.group(1)] = m.group(3).strip()
    return flags


def format_key(name, value, kind):
    """Report one active macro, or None if it is not a configuration choice.

    'toggle' (and a key known only through a -D option) gives NAME.
    'value' gives NAME=VALUE, so the weight of WJ_GRADP or the block mode
    of SINGLE stays visible.  'alias' (HZR -> Hz, MPI_COMM_WORLD ->
    ocean_grid_comm) and 'function' (DOLOOP2D(...)) name an implementation
    detail, not a choice, and are left out.
    """
    if kind in ("alias", "function"):
        return None
    if kind == "value" or (kind is None and value):
        return f"{name}={value}"
    return name


def get_code_version(srcdir):
    """`git describe --tags --always --dirty` in srcdir, or 'unknown'."""
    if not srcdir:
        return "unknown"
    try:
        out = subprocess.check_output(
            ["git", "-C", srcdir, "describe", "--tags", "--always", "--dirty"],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    return out or "unknown"


def _md5(path):
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def get_local_files(listfile):
    """
    'name(md5) ...' for the files copied from the run directory by jobcomp
    that differ from the sources (or do not exist there): jobcomp compares
    each file with the copy it replaces and lists only those.
    cppdefs.h and param.h always differ (they define the configuration)
    and are not listed.
    """
    if not listfile or not os.path.isfile(listfile):
        return "unknown"
    with open(listfile) as f:
        names = [n for n in f.read().split() if n not in ("cppdefs.h", "param.h")]
    # Names are relative to the file itself, normally the run directory.
    base = os.path.dirname(listfile) or "."
    items = []
    for name in sorted(set(names)):
        try:
            items.append(f"{name}({_md5(os.path.join(base, name))[:8]})")
        except OSError:
            items.append(f"{name}(?)")
    return " ".join(items) if items else "none"


# ---------------------------------------------------------------------------
# Fortran 90 module template
# ---------------------------------------------------------------------------

MODULE_TEMPLATE = """\
#include "cppdefs.h"
!=======================================================================
!  MODULE cppdefs_info  --  auto-generated, DO NOT EDIT
!
!  Regenerated at build time by gen_cppdefs_info.py from the active CPP
!  keys resolved on cppdefs.h (+ cppdefs_dev.h) by the preprocessor.
!
!  Code version  : {code_version}
!  Active keys   : {n}
!=======================================================================

MODULE cppdefs_info
   implicit none
   private

   public :: print_cppdefs
   public :: code_version, local_files

   integer, parameter :: n_active_keys = {n}
   integer, parameter :: key_len       = {key_len}

   ! git describe of the sources, 'unknown' if not available
   character(len={cv_len}), parameter :: code_version = '{code_version}'
   ! Files overridden from the run directory (filled by print_cppdefs)
   character(len={lf_len}) :: local_files = ' '

contains

   !---------------------------------------------------------------------
   !  print_cppdefs
   !  Fill Coptions (written by put_global_atts as a NetCDF global
   !  attribute) and print the active keys on the master rank.
   !---------------------------------------------------------------------
   subroutine print_cppdefs(ierr)
      use param, ONLY: stdout
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(inout) :: ierr
      integer :: i, is, ie
      character(len=key_len) :: active_keys(n_active_keys)
#include "strings.h"

      ! One assignment per key: a single long array constructor makes
      ! the AGRIF conv tool crash (statement too long).
{keys_list}
{local_files_fill}

      Coptions = ' '
      is = 1
      do i = 1, n_active_keys
         ie = is + len_trim(active_keys(i)) - 1
         if (ie > max_opt_size) then
            MPI_master_only write (stdout, '(/1x,A,A/14x,A)') &
               'CPPDEFS_INFO -- ERROR: insufficient size of string Coptions ', &
               'in file "strings.h".', 'Increase the size and recompile.'
            ierr = ierr + 1
            return
         end if
         Coptions(is:ie) = trim(active_keys(i))
         is = ie + 2
      end do

      MPI_master_only write (stdout, '(/1x,A/)') 'Activated C-preprocessing Options:'
      do i = 1, n_active_keys
         MPI_master_only write (stdout, '(10x,A)') trim(active_keys(i))
      end do
      MPI_master_only write (stdout, '(/1x,A,1x,A)') 'Code version:', trim(code_version)
      MPI_master_only write (stdout, '(1x,A,1x,A/)') 'Local files :', trim(local_files)
   end subroutine print_cppdefs

END MODULE cppdefs_info
"""


def format_string_fill(var, text, width=50):
    """Assign text to var by short substrings (keeps statements short)."""
    return "\n".join(
        f"      {var}({i + 1}:{i + len(text[i:i + width])}) = " f"'{text[i:i + width]}'"
        for i in range(0, len(text), width)
    )


def format_keys_list(keys):
    return "\n".join(
        f"      active_keys({i}) = '{k.replace(chr(39), chr(39) * 2)}'"
        for i, k in enumerate(keys, start=1)
    )


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--cppdefs", default="cppdefs.h")
    ap.add_argument("--dev", default="cppdefs_dev.h")
    ap.add_argument("--cpp", default="cpp")
    ap.add_argument("--cppflags", default="")
    ap.add_argument("-I", dest="includes", action="append", default=["."])
    ap.add_argument("-o", dest="out", default="cppdefs_info.F90")
    ap.add_argument(
        "--srcdir", default="", help="CROCO source directory (for git describe)"
    )
    ap.add_argument(
        "--local-files",
        default="",
        help="file listing the sources overridden by jobcomp",
    )
    args = ap.parse_args()

    whitelist, kinds = read_whitelist([args.cppdefs, args.dev])
    flags = active_flags(args.cpp, args.cppflags, args.includes, args.cppdefs)
    keys = sorted(
        k
        for k in (
            format_key(name, value, kinds.get(name))
            for name, value in flags.items()
            if name in whitelist
        )
        if k
    )

    if not keys:
        print("[gen_cppdefs_info] ERROR: no active CPP keys found.", file=sys.stderr)
        sys.exit(1)

    key_len = max(len(k) for k in keys)
    keys_list = format_keys_list(keys)
    version = get_code_version(args.srcdir)
    locals_ = get_local_files(args.local_files)

    with open(args.out, "w", encoding="utf-8") as f:
        f.write(
            MODULE_TEMPLATE.format(
                n=len(keys),
                key_len=key_len,
                keys_list=keys_list,
                code_version=version,
                cv_len=len(version),
                lf_len=len(locals_),
                local_files_fill=format_string_fill("local_files", locals_),
            )
        )

    print(
        f"[gen_cppdefs_info] {len(keys)} active CPP keys, "
        f"version={version} -> {args.out}"
    )


if __name__ == "__main__":
    main()
