file(REMOVE_RECURSE
  "libsundials_fnvecmanyvector_mod.a"
  "libsundials_fnvecmanyvector_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fnvecmanyvector_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
