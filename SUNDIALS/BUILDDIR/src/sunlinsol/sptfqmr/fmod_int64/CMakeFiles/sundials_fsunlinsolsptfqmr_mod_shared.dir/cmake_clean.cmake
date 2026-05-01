file(REMOVE_RECURSE
  "libsundials_fsunlinsolsptfqmr_mod.pdb"
  "libsundials_fsunlinsolsptfqmr_mod.so"
  "libsundials_fsunlinsolsptfqmr_mod.so.5"
  "libsundials_fsunlinsolsptfqmr_mod.so.5.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunlinsolsptfqmr_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
