#ifndef SIBSWIFT_NATIVE_FP_SAFE_H
#define SIBSWIFT_NATIVE_FP_SAFE_H

// Build-safety facts from each numerical native translation unit. These are
// ordinary C++ helpers, not .Call entries; sibswift_compile_fp_safe_cpp()
// AND-combines them so a relaxed translation unit anywhere in the numerical
// set disables the public native dispatch contract.
int sibswift_fp_safe_kernels();
int sibswift_fp_safe_native_dosage();
int sibswift_fp_safe_mendelian_conflict();
int sibswift_fp_safe_parent_likelihood();
int sibswift_fp_safe_ref_sib_ibs();
int sibswift_fp_safe_topk();
int sibswift_fp_safe_relative_likelihood();

#endif
