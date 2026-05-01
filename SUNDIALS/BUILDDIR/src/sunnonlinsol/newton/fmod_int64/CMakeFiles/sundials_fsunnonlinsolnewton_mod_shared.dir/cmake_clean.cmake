file(REMOVE_RECURSE
  "libsundials_fsunnonlinsolnewton_mod.pdb"
  "libsundials_fsunnonlinsolnewton_mod.so"
  "libsundials_fsunnonlinsolnewton_mod.so.4"
  "libsundials_fsunnonlinsolnewton_mod.so.4.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunnonlinsolnewton_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
