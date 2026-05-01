file(REMOVE_RECURSE
  "libsundials_fsunlinsolband_mod.a"
  "libsundials_fsunlinsolband_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsolband_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
