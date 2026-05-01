file(REMOVE_RECURSE
  "libsundials_fsunlinsolpcg_mod.a"
  "libsundials_fsunlinsolpcg_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsolpcg_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
