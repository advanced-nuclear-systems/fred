file(REMOVE_RECURSE
  "libsundials_fsunlinsoldense_mod.pdb"
  "libsundials_fsunlinsoldense_mod.so"
  "libsundials_fsunlinsoldense_mod.so.5"
  "libsundials_fsunlinsoldense_mod.so.5.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsoldense_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
