file(REMOVE_RECURSE
  "libsundials_sunlinsolsptfqmr.pdb"
  "libsundials_sunlinsolsptfqmr.so"
  "libsundials_sunlinsolsptfqmr.so.5"
  "libsundials_sunlinsolsptfqmr.so.5.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C)
  include(CMakeFiles/sundials_sunlinsolsptfqmr_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
