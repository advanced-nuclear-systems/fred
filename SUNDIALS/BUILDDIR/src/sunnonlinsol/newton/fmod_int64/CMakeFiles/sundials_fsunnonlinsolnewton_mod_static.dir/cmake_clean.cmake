file(REMOVE_RECURSE
  "libsundials_fsunnonlinsolnewton_mod.a"
  "libsundials_fsunnonlinsolnewton_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunnonlinsolnewton_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
