file(REMOVE_RECURSE
  "libsundials_fida_mod.pdb"
  "libsundials_fida_mod.so"
  "libsundials_fida_mod.so.7"
  "libsundials_fida_mod.so.7.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fida_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
