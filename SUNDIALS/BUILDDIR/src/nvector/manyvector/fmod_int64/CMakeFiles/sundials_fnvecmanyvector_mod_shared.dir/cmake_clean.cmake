file(REMOVE_RECURSE
  "libsundials_fnvecmanyvector_mod.pdb"
  "libsundials_fnvecmanyvector_mod.so"
  "libsundials_fnvecmanyvector_mod.so.7"
  "libsundials_fnvecmanyvector_mod.so.7.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fnvecmanyvector_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
