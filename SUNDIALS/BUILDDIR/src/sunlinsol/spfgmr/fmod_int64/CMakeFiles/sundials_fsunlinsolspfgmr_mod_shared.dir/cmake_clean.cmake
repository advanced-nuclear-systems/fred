file(REMOVE_RECURSE
  "libsundials_fsunlinsolspfgmr_mod.pdb"
  "libsundials_fsunlinsolspfgmr_mod.so"
  "libsundials_fsunlinsolspfgmr_mod.so.5"
  "libsundials_fsunlinsolspfgmr_mod.so.5.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsolspfgmr_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
