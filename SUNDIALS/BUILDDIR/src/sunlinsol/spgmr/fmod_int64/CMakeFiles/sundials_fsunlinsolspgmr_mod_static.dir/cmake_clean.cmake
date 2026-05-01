file(REMOVE_RECURSE
  "libsundials_fsunlinsolspgmr_mod.a"
  "libsundials_fsunlinsolspgmr_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsolspgmr_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
