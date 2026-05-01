file(REMOVE_RECURSE
  "libsundials_fsunnonlinsolfixedpoint_mod.pdb"
  "libsundials_fsunnonlinsolfixedpoint_mod.so"
  "libsundials_fsunnonlinsolfixedpoint_mod.so.4"
  "libsundials_fsunnonlinsolfixedpoint_mod.so.4.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunnonlinsolfixedpoint_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
