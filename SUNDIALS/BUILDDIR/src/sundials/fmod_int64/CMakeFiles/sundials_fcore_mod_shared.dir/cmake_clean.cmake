file(REMOVE_RECURSE
  "libsundials_fcore_mod.pdb"
  "libsundials_fcore_mod.so"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fcore_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
