file(REMOVE_RECURSE
  "libsundials_fnvecserial_mod.pdb"
  "libsundials_fnvecserial_mod.so"
  "libsundials_fnvecserial_mod.so.7"
  "libsundials_fnvecserial_mod.so.7.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fnvecserial_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
