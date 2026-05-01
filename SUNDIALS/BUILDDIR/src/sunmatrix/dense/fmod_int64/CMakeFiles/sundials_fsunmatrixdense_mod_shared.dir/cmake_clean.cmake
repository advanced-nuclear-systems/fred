file(REMOVE_RECURSE
  "libsundials_fsunmatrixdense_mod.pdb"
  "libsundials_fsunmatrixdense_mod.so"
  "libsundials_fsunmatrixdense_mod.so.5"
  "libsundials_fsunmatrixdense_mod.so.5.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunmatrixdense_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
