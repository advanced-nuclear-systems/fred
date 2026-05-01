file(REMOVE_RECURSE
  "libsundials_fsunlinsolspfgmr_mod.a"
  "libsundials_fsunlinsolspfgmr_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsolspfgmr_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
