file(REMOVE_RECURSE
  "libsundials_fsunlinsolspbcgs_mod.a"
  "libsundials_fsunlinsolspbcgs_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsolspbcgs_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
