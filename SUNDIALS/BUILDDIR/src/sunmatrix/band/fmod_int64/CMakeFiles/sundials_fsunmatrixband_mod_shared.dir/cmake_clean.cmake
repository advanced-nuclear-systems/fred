file(REMOVE_RECURSE
  "libsundials_fsunmatrixband_mod.pdb"
  "libsundials_fsunmatrixband_mod.so"
  "libsundials_fsunmatrixband_mod.so.5"
  "libsundials_fsunmatrixband_mod.so.5.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunmatrixband_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
