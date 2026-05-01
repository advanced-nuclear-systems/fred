file(REMOVE_RECURSE
  "libsundials_fsunmatrixdense_mod.a"
  "libsundials_fsunmatrixdense_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunmatrixdense_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
