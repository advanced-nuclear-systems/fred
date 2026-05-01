file(REMOVE_RECURSE
  "libsundials_fnvecserial_mod.a"
  "libsundials_fnvecserial_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fnvecserial_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
