file(REMOVE_RECURSE
  "libsundials_fsunmatrixsparse_mod.pdb"
  "libsundials_fsunmatrixsparse_mod.so"
  "libsundials_fsunmatrixsparse_mod.so.5"
  "libsundials_fsunmatrixsparse_mod.so.5.1.1"
)

# Per-language clean rules from dependency scanning.
foreach(lang C Fortran)
  include(CMakeFiles/sundials_fsunmatrixsparse_mod_shared.dir/cmake_clean_${lang}.cmake OPTIONAL)
endforeach()
