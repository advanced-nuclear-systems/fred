file(REMOVE_RECURSE
  "libsundials_fsunlinsolband_mod.pdb"
  "libsundials_fsunlinsolband_mod.so"
  "libsundials_fsunlinsolband_mod.so.5"
  "libsundials_fsunlinsolband_mod.so.5.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsolband_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
