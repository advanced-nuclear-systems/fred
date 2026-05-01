file(REMOVE_RECURSE
  "libsundials_core.pdb"
  "libsundials_core.so"
  "libsundials_core.so.7"
  "libsundials_core.so.7.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C)
  include(CMakeFiles/sundials_core_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
