file(REMOVE_RECURSE
  "libsundials_fsunlinsolsptfqmr_mod.a"
  "libsundials_fsunlinsolsptfqmr_mod.pdb"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsolsptfqmr_mod_static.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
