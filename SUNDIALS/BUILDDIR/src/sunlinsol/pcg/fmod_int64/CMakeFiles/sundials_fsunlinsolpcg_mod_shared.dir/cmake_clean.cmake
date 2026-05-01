file(REMOVE_RECURSE
  "libsundials_fsunlinsolpcg_mod.pdb"
  "libsundials_fsunlinsolpcg_mod.so"
  "libsundials_fsunlinsolpcg_mod.so.5"
  "libsundials_fsunlinsolpcg_mod.so.5.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsolpcg_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
