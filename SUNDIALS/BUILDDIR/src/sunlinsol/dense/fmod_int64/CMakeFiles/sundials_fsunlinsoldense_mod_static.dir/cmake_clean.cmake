file(REMOVE_RECURSE
  "libsundials_fsunlinsoldense_mod.a"
  "libsundials_fsunlinsoldense_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsoldense_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
