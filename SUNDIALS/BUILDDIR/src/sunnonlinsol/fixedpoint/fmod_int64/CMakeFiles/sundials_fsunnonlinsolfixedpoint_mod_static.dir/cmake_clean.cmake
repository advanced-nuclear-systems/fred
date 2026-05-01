file(REMOVE_RECURSE
  "libsundials_fsunnonlinsolfixedpoint_mod.a"
  "libsundials_fsunnonlinsolfixedpoint_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunnonlinsolfixedpoint_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
