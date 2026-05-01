file(REMOVE_RECURSE
  "libsundials_fsunmatrixband_mod.a"
  "libsundials_fsunmatrixband_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunmatrixband_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
