file(REMOVE_RECURSE
  "libsundials_fsunlinsolspgmr_mod.pdb"
  "libsundials_fsunlinsolspgmr_mod.so"
  "libsundials_fsunlinsolspgmr_mod.so.5"
  "libsundials_fsunlinsolspgmr_mod.so.5.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsolspgmr_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
