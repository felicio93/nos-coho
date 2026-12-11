help([[
loads UFS-Coastal prerequisites for Gaea C6 with ESMF 8.9.1: spack-stack 2.1.1
(ue-oneapi-2025.2.1), Intel oneAPI 2025.2.1 (ifx/icx) + Cray MPICH 8.1.32.
ESMF 8.9 instead of the 8.8.0 of UFS-Coastal's ufs_gaeac6.*.lua and of the
stack's ufs-weather-model-env (ESMCI_MeshDual.C dual-mesh bug for
element-centred meshes crossing the antimeridian, e.g. the Alaska mesh).
The libraries of ufs-weather-model-env/1.0.0 are loaded one by one, without
MAPL (built against ESMF 8.8; only GOCART needs it).
]])

whatis("Description: UFS-Coastal build environment, Gaea C6, ESMF 8.9.1 (antimeridian-safe)")

prepend_path("MODULEPATH", "/ncrc/proj/epic/spack-stack/c6/spack-stack-2.1.1/envs/ue-oneapi-2025.2.1/modules/Core")

load("stack-intel-oneapi-compilers/2025.2.1")
load("stack-cray-mpich/8.1.32")

local libs = {
  "hdf5/1.14.5", "netcdf-c/4.9.2", "netcdf-fortran/4.6.1",
  "parallel-netcdf/1.12.3", "parallelio/2.6.2", "esmf/8.9.1",
  "fms/2025.03-gfs-constants", "scotch/7.0.10",
  "bacio/2.6.0", "w3emc/2.13.0", "g2/3.5.1", "g2tmpl/1.17.0", "ip/5.4.0",
  "crtm/3.1.3",
}
for _, m in ipairs(libs) do load(m) end
-- NCEPLIBS-sp: not in spack-stack 2.1.1 (merged into ip 5), but UFS-Coastal's
-- top-level CMakeLists.txt requires it for every app (only UFSATM/UPP link
-- it). Built once from https://github.com/NOAA-EMC/NCEPLIBS-sp v2.5.0 with
-- the compilers above (cmake -DOPENMP=OFF), installed here:
prepend_path("CMAKE_PREFIX_PATH", "/ncrc/proj/nos-surge/Felicio.Cassalho/libs/sp-2.5.0")

unload("darshan-runtime")
unload("cray-libsci")

setenv("CC",  "cc")
setenv("CXX", "CC")
setenv("FC",  "ftn")
setenv("CMAKE_Platform", "gaeac6.intelllvm")
