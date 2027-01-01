# Building the executables

## Building the executables (build phase)

`--phase build` compiles what a project needs and installs it into `M{ID}/bin/`
under the names listed in `executables:` (project.yaml). It is the first phase
of `--phase all`, and a target that is already built is skipped, so it costs
nothing when nothing changed.

```bash
coho --run --phase build --config $CFG                       # every target of build.yaml
coho --run --phase build --only hycom_utils --config $CFG    # one target
python -m coho.build --config $CFG --target schism --dry-run # only render the job script
```

**How it works.** For each target the login node (the only place with git and
network) clones or fetches the source into `build.source_root` and checks out
`ref`; the checkout belongs to the workflow, and the build stops if it has
local modifications. One SLURM job per target then compiles out of tree (no
network needed), installs the products into `M{ID}/bin/`, writes
`M{ID}/bin/BUILD_INFO.yaml` and the sentinel `M{ID}/build/<target>.done`. The
phase waits for the jobs (final states checked with `sacct`) and stops if a
target is not built. Job resources: `slurm.build_cpus` (8), `build_mem`
(`16G`), `build_walltime` (`02:00:00`); UFS targets use `build_ufs_mem`
(`32G`) and `build_ufs_walltime` (`03:00:00`; the UFS+WW3 compile takes about
an hour).

### build.yaml

```yaml
build:
  machine: hercules           # coho/build/machines/hercules.yaml, or a path to your own
  source_root: /abs/path      # clones and build dirs; outside the repo and M*; no default
  sources:                    # one checkout per source
    schism:      {repo: https://github.com/schism-dev/schism.git, ref: master}
    ufs-coastal: {repo: https://github.com/oceanmodeling/ufs-coastal.git, ref: feature/coastal_app}
  targets:
    schism:        {kind: schism, source: schism, toolchain: schism_intel, exe_key: schism,
                    options: {NO_PARMETIS: true, PREC_EVAP: true, BLD_STANDALONE: true,
                              SH_MEM_COMM: true, OLDIO: false, TVD_LIM: VL}}
    hycom_utils:   {kind: hycom_utils, source: schism, toolchain: schism_intel, ssh_max_3Dth: 20}
```

`ref` is a branch, tag or commit. The templates use `master` /
`feature/coastal_app` (track upstream); the resolved commit and every UFS
submodule commit are recorded in `BUILD_INFO.yaml`, so a moving branch is
always traceable. Pin a tag or commit to freeze a version.

**Component overrides.** A source can move some of its git submodules to
another commit, e.g. the SCHISM and SCHISM-ESMF inside UFS-Coastal to their
upstream master (`ufs_schism_cice` does this):

```yaml
  sources:
    ufs-coastal-cice:
      repo: https://github.com/oceanmodeling/ufs-coastal.git
      ref: feature/coastal_app
      submodules:
        SCHISM-interface/SCHISM:      {repo: https://github.com/schism-dev/schism.git, ref: master}
        SCHISM-interface/SCHISM-ESMF: {ref: master}    # repo: the submodule's own remote
```

Give such a variant its own source name: the checkout directory is named after
the source, so other projects' checkouts are untouched. `BUILD_INFO.yaml`
records the override commits.

**Patches.** A source can also list patches kept in coho
(`coho/build/patches/`), applied with `git apply` inside a directory of the
checkout after the checkout and the overrides, and reverted before the next
update (so the checkout counts as clean). Their text is part of the recipe
hash, and `BUILD_INFO.yaml` records them. `ufs_schism_cice` uses
`cice_coastal_snow.patch`: CICE's coastal mode took snow only from a
negative `Faxa_rain`, so ERA5 forcing gave no snow; with the patch it uses
`Faxa_snow` (DATM `SRATE_surface`, from ERA5 `msr` through `sflux_prc`
`srate`) and rain = total - snow. `ufs_schism_ww3` can use `ww3_implicit_mlim.patch` (WW3 `w3profsmd_pdlib.F90`:
the Miche-style depth limit on Hs applied after the implicit solve, which
`W3SRCE` skips with `IMPSOURCE = T`) and `ww3_jgs_converge_pr1616.patch`
(NOAA-EMC WW3 PR #1616: the implicit solver's convergence test uses the
restored spectrum; not yet in the UFS-Coastal WW3), both with `dir: WW3`.
`ww3_sin4_diag.patch` (WW3 `w3src4md.F90`, diagnostics only) reports the node,
position and spectrum when `w3sin4`'s high-frequency stress lookup gets a
negative or NaN spectral tail (the index WW3 leaves without a lower bound,
which segfaults there), as lines starting `NOSCOHO_SIN4` in the run's output,
and uses the table's lowest row so the run goes on.
A patched source must not be shared with
unpatched projects:

```yaml
    ufs-coastal-cice:
      ...
      patches:
        - {dir: CICE-interface/CICE, file: cice_coastal_snow.patch}
```

**`compile_definitions`** (UFS targets): preprocessor macros added to every
directory of the build through `-DCMAKE_PROJECT_INCLUDE` (a two-line cmake file
in the build directory). Use it for a macro a component's CMakeLists would
drop: ufs-coastal's `SCHISM-interface/CMakeLists.txt` replaces
`CMAKE_Fortran_FLAGS`, so `-DCMAKE_Fortran_FLAGS=-D...` in `make_opt` never
reaches the SCHISM cap. `ufs_schism_cice` sets `compile_definitions:
[UFS_CICE]`: schism-esmf master tests `UFS_CICE`, which ufs-coastal does not
define for the cap yet; without it the cap's ice coupling compiles out with no
error (check: `strings <build>/ufs_build/SCHISM-interface/CMakeFiles/schism.dir/SCHISM-ESMF/src/schism/schism_nuopc_cap.F90.o | grep -c Fioi_meltw`
must be > 0).

**SCHISM flag names.** SCHISM master (e49b8e04, Nov 2026) renamed
`USE_ATMOS`/`USE_WW3`/`USE_CICE` to `UFS_ATMOS`/`UFS_WW3`/`UFS_CICE` and
silently ignores the old names. A UFS build with an overridden (master) SCHISM
needs the new names in `make_opt` (`-DUFS_ATMOS=ON ...`); the SCHISM that
ufs-coastal pins still uses the old ones.

| `kind` | Builds | Installed into `bin/` as | Notes |
|--------|--------|--------------------------|-------|
| `schism` | standalone SCHISM (`pschism`): `cmake -C <schism>/cmake/<machine cache> -D<options>`, `make pschism` | `executables.<exe_key>` | the built name follows from the options (e.g. `pschism_HERCULES_NO_PARMETIS_PREC_EVAP_BLD_STANDALONE_SH_MEM_COMM_TVD-VL`); `USE_WWM: true` gives the SCHISM+WWM build |
| `ufs` | UFS-Coastal through its own `tests/compile.sh` (`make_opt`, `compile_id`) | `fv3_<compile_id>.exe` (as `executables.<exe_key>`), `modules.fv3_<compile_id>.lua`, `install_tools` (e.g. `ww3_ounp`) | the modulefile comes from the machine profile (ESMF 8.9.0b14 on Hercules) and is the one run jobs load |
| `hycom_utils` | `gen_hot_from_hycom_0`, `gen_3Dth_from_hycom`, `gen_nudge_from_hycom`, each `_noscaling` and `_noscaling_lonshift` | `executables.gen_hotstart/gen_3Dth/gen_nudge` and their `_lonshift` variants | generated at build time from the pristine SCHISM sources (see below) |
| `combine_hotstart` | `combine_hotstart7` | `executables.combine_hotstart` | |
| `combine_output_mpi` | `combine_output11_MPI` (with `mpiifort`, not the GNU `mpif90`) | `executables.combine_output` | UFS models (old I/O) |
| `partition_tools` | `metis_prep`, `gpmetis` (METIS built in a copy of the tree), `partition_offline.pl` | `metis_prep`, `gpmetis`, `partition_offline.pl` | `bin/partition_offline.pl <ncompute>` in a directory with `hgrid.gr3` and `vgrid.in` writes `partition.prop.<ncompute>` (compute cores, excluding scribes) |

**Machine profiles.** `coho/build/machines/<name>.yaml` holds everything
that depends on the HPC: the module list, compilers and MPI wrapper of each
toolchain, the name of SCHISM's own cmake cache for the machine
(`cmake/SCHISM.local.<machine>` ships with SCHISM for many HPCs) and, for UFS,
the modulefile (`hercules_ufs_esmf890.lua`, shipped verbatim). Porting to
another HPC means adding a profile like `hercules.yaml` (and its UFS modulefile).

**Skipping and rebuilding.** A target's sentinel holds a *recipe hash*: its
`build.yaml` block, the source `repo`+`ref`, the toolchain, the modulefile text
and the code that builds it (compile commands, patches, job template). Changing
any of those rebuilds the target; an unchanged recipe is skipped even if
`master` has moved. To force a rebuild delete `M{ID}/build/<target>.done`
(`--refresh` never touches it).

**`BUILD_INFO.yaml`** records, for every installed file: target, build time,
recipe hash, sha256, machine and toolchain, modules, compiler and cmake
versions, options (and the UFS `make_opt`, modulefile sha256 and ESMF
installation), the source repo/ref/commit/describe and submodule commits.

### HYCOM utilities and longitudes

The stock `gen_*_from_hycom` utilities expect scaled shorts and do no longitude
conversion. `hycom_utils` therefore builds, from the pristine upstream source
(`coho/build/hycom_patches.py`; every edit must match exactly once, so an
upstream change fails the build instead of producing a wrong executable):

- `_noscaling`: the `*1.e-3+20` scaling removed, `rjunk = -29999` (fill
  value -30000). `ssh_max_3Dth` sets the |SSH| limit of `gen_3Dth` (stock 6;
  the Bering/Alaska recipe uses 20). The temperature floor is the stock -2.
- `_noscaling_lonshift`: additionally `where (xind > 180) xind = xind - 360`
  right after the HYCOM longitude axis is read (HYCOM 0-360 -> mesh -180..180;
  only valid when the shifted axis is still increasing, i.e. HYCOM does not
  cross 180).

The choice is made **at run time**, before `gen_hotstart` / `gen_3Dth` /
`gen_nudge` submit: the workflow compares `fix/hgrid.ll` with the `xlon` axis of
the first `TS_1.nc`, prints both overlaps and picks the plain or `_lonshift`
executable. `hycom_lon_shift: auto|true|false` (in `<model>.yaml`) overrides it.
It stops before submitting if no mesh node falls inside the HYCOM grid: the
utilities would otherwise fill every node with the constants of
`gen_*_from_nc.in` without any error (see Troubleshooting). Alaska (mesh and
HYCOM both 0-360, `lon_reference: "360"`) uses the plain executables; a
-180..180 mesh with HYCOM downloaded as 0-360 and not crossing 180 (e.g.
STOFS-3D-Atlantic) uses `_lonshift`. Run the utilities with `ulimit -s unlimited`
(the job templates do).

After the jobs, `plot_hycom_outputs` verifies the files and plots them (see
Steps by phase).
