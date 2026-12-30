# CROCO reference output hashes

This directory stores fixed NetCDF reference digests used by `bench-croco.py`
when `--debug --hash-ref` is passed (defaults to `DEV/references/data`). Hash checking is **only**
active for debug runs; non-debug runs and jobs without `--hash-ref` keep their
existing behaviour.

## Canonicalization

`hash_netcdf.py` computes a **BLAKE2b-256** digest (`hashlib.blake2b`,
`digest_size=32`, lowercase hex) with canonicalization version
`check-py-v1`. Canonicalization rules:

- variables named `spherical`, `hc`, and `time_step` are skipped;
- the outer layer of 2-D/3-D/4-D variables is removed because it may contain
  uninitialized data (e.g. `[1:-1, 1:-1]` for 2-D);
- all other ranks (0-D, 1-D, >=5-D) are hashed in full;
- global attributes, variable attributes, history, timestamps, and container
  metadata are not hashed;
- variables are visited in sorted name order, arrays are made contiguous and
  converted to little-endian byte order, and the variable name, dtype, shape,
  and raw bytes are fed to the hash with unambiguous separators.

The digest includes **all non-skipped variables present in the file**.

## JSON schema

One file per case: `DEV/references/data/<CASE>.json`. Files are intentionally minimal;
the hash algorithm and canonicalization live in `hash_netcdf.py`:

```json
{
  "contexts": {
    "gfortran/debug/bit_identical_math=false": {
      "files": {
        "thacker_his.nc": "<64-hex>"
      },
      "restart_files": {
        "croco_restart.nc": "<64-hex>"
      }
    }
  }
}
```

- `files` holds final outputs corresponding to `check_outputs`.
- `restart_files` is optional and holds only restart-only files
  (`croco_restart.nc`); restarted final outputs are checked against `files`.
- Non-restart cases omit `restart_files`.
- No other metadata is stored in the JSON files.
- Other compiler contexts may be added to the same file later; updating one
  context preserves the others.
- JSON files are written with mode `0666 & ~umask` (normally `0644`).

### Context key derivation

The context is derived from the selected variant and `--debug`. The compiler is
derived from the variant's `configure` `FC=...` value (or the family default
only for plain GNU/OpenMP builds), not merely from `tuning_familly`:

```text
<compiler>/debug/bit_identical_math=<true|false>
```

- `tuning_familly: gnu` with no `FC=` (plain sequential/OpenMP) -> `gfortran`
- `FC=gfortran` -> `gfortran`
- `FC=ifx` / `FC=mpiifx` -> `ifx`
- `FC=ifort` / `FC=mpiifort` -> `ifort` (distinct from `ifx`)
- `FC=nvfortran` -> `nvfortran`
- `--with-bit-identical-run` in the
  variant `configure` -> `true`, else `false`
- Special/instrumented GNU builds such as `sequential-memcheck`
  (`-fsanitize`) and `poseidon` (`--with-optim=poseidon`), custom
  `FFLAGS`/`CFLAGS`, and unknown `FC=` compilers raise an explicit error instead
  of silently sharing a `gfortran`/`ifx` context.

Current mappings used by the generator:

| compiler | context | reference variant |
|---|---|---|
| `gfortran` | `gfortran/debug/bit_identical_math=false` | `sequential` |
| `ifx` | `ifx/debug/bit_identical_math=false` | `sequential-ifx` |
| `ifort` | `ifort/debug/bit_identical_math=false` | `sequential-ifort` |
| `nvfortran` | `nvfortran/debug/bit_identical_math=true` | `sequential-nvfortran-bitident` |

MPI/OpenMP/GPU debug variants with the same compiler context compare against
the same stored reference digests.

## Commands

The entry point is `DEV/references/update_hashes.py`; run it with a Python that
has `netCDF4`/`numpy`.

```sh
# Hash one NetCDF file and print the 64-hex digest
DEV/references/update_hashes.py compute FILE.nc

# Validate all reference JSON files (no rundir needed)
DEV/references/update_hashes.py validate

# Generate/update reference JSONs from a real bench work directory
DEV/references/update_hashes.py update \
  --compiler gfortran --rundir BENCH/rundir \
  --cases CASE1,CASE2 [--force] [--dry-run]

# Select every non-realist case with check_outputs
DEV/references/update_hashes.py update \
  --compiler gfortran --rundir BENCH/rundir --all-non-realist

# Verify existing reference JSONs against a work directory (no writes)
DEV/references/update_hashes.py verify \
  --compiler gfortran --rundir BENCH/rundir --cases CASE1,CASE2
```

`update` and `verify` validate the rundir before hashing using
`<rundir>/<CASE>/<reference_variant>/bench_build.json` (compiler, debug,
math_bit_identical). Per-case files store only digests.

`update` only hashes existing regular NetCDF files; a missing output/restart
file is an error and nothing is written. Existing context entries are never
overwritten unless their content is unchanged or `--force` is passed.
`--dry-run` prints a unified diff without writing. JSON files are written
atomically with `indent=2`, `sort_keys=True`, and a trailing newline.

`--cases` rejects realist cases (`croco_files_path` present) and cases with
empty `check_outputs` instead of silently skipping them. `verify` also errors
on an empty `check_outputs` case. `--all-non-realist` filters those cases out.

For a restart-enabled case, `update` expects
`<rundir>/<CASE>/<reference_variant>-rst/` and checks that restarted final
outputs match `files`; only `croco_restart.nc` is stored in `restart_files`.
A restarted run directory is detected from its presence or an existing
`restart_files` section.

## Generation rules and current scope

- Digests are generated only from real sequential debug simulations. Do not
  hand-edit, invent, or placeholder hashes.
- `--force` is for intentional numerical updates; always review the JSON diff
  and note intentional numerical changes in `CHANGELOG.md` before committing.
- gfortran, ifx, and nvfortran contexts are populated. The code also supports
  `ifort/debug/bit_identical_math=false`; generate it later with
  `--compiler ifort`.
- `FLASH_RIP` has no ifx context: its ifx debug build fails with a bounds-check
  compiler error in `module_mld.F90`.
- CI wires `--hash-ref` into supported gfortran, ifx, and nvfortran debug
  matrix entries. Realist debug jobs, non-debug jobs, plotphy, and performance
  jobs remain unchanged.

## Regeneration notes

Regenerate references in the same CI image/CPU class as the runners, review the
JSON diff, and commit with `--force`:

```sh
# Example inside the CI image (needs /data and registry access):
docker run --rm -v "$PWD:/src" -w /src \
  registry.gitlab.inria.fr/croco-ocean/croco_docker/ubuntu_gfortran_parallel_io:dev \
  bash -lc '
    source /opt/venv/bin/activate
    cd /src/BENCH
    ./bench-croco.py --case CASE1 --variants sequential \
      --debug --host host_ci --data-root-path /data --rebuild --no_date_in_result_dir
    /src/DEV/references/update_hashes.py update --compiler gfortran \
      --rundir /src/BENCH/rundir --cases CASE1 --force
  '
```

Validate metadata with `DEV/references/update_hashes.py validate`; verify
digests with `update_hashes.py verify --compiler ... --rundir ...` against a
real work directory, or `bench-croco.py --debug --hash-ref`.

Note for `THACKER`: a `--restart` run also produces a non-restarted leg with
`ldefhis=false` applied by `apply_restart_patches()`, which differs from a plain
`--debug` non-restart run. The current `THACKER.json` `files` digest was
generated from that restart-mode non-restarted leg, matching the enabled
`restart_wetdry` CI job. Regenerate it from the same run mode if a plain
`--debug` THACKER job is enabled later.
