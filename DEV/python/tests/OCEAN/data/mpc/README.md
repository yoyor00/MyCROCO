# mpc golden files

`*.out.f` is the output of the original Fortran `OCEAN/mpc.F` (removed after
`c78a02752`) for the matching `*.in.f`.  `test_mpc.py` checks that
`OCEAN/python/stage_scripts/mpc.py` reproduces them byte for byte.

- `grid_stiffness.in.f`: `cpp -P -traditional -DLinux -DOPENMP` output of
  `OCEAN/grid_stiffness.F` (`C$OMP`, `!$acc`, real constants, folding).
- `step_excerpt.in.f`: lines 2300-2700 of the same preprocessing of
  `OCEAN/step.F` (`C$OMP` and `do tile=my_...` zig-zag loops).
- `edge_cases.in.f`: synthetic cases for every transform and error message.

Do not regenerate these with `mpc.py`.  To add a case, use the original:

```sh
git show c78a02752:OCEAN/mpc.F > mpc.F
cpp -P -traditional mpc.F > mpc_.f && gfortran -O2 -o mpc_ref mpc_.f
./mpc_ref < NAME.in.f > NAME.out.f
```

Behaviour added in `mpc.py` (e.g. `!$pos` lines) is tested in `test_mpc.py`,
not here.
