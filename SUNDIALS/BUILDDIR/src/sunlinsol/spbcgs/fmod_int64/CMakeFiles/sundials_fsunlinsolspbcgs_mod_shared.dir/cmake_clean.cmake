file(REMOVE_RECURSE
  "libsundials_fsunlinsolspbcgs_mod.pdb"
  "libsundials_fsunlinsolspbcgs_mod.so"
  "libsundials_fsunlinsolspbcgs_mod.so.5"
  "libsundials_fsunlinsolspbcgs_mod.so.5.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsolspbcgs_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
