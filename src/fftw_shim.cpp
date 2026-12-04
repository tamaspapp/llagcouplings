// This code avoids the argument copies that fftwtools' own R wrappers 
// mvfftw_r2c/mvfftw_c2r perform, by explicitly calling the no-copy
// .Call() interface instead of fftwtools' old .C() interface.
// 
// Linkage against fftwtools' internals is done in R/zzz.R once,
// when the pacakge loads.

#include <Rcpp.h>
using namespace Rcpp;

typedef void (*cmvfft_r2c_t)(int*, int*, double*, Rcomplex*, int*);
typedef void (*cmvfft_c2r_t)(int*, int*, Rcomplex*, double*, int*);

// [[Rcpp::export]]
ComplexMatrix fftw_r2c_(SEXP fn_ptr, NumericMatrix data, int fftplanopt = 0) {
  int n = data.nrow(), m = data.ncol();
  int nc = n / 2 + 1;
  ComplexMatrix res(nc, m);
  cmvfft_r2c_t fn = (cmvfft_r2c_t) R_ExternalPtrAddr(fn_ptr);
  int n_ = n, m_ = m, opt_ = fftplanopt;
  fn(&n_, &m_, REAL(data), COMPLEX(res), &opt_);
  return res;
}

// [[Rcpp::export]]
NumericMatrix fftw_c2r_(SEXP fn_ptr, ComplexMatrix data, int n, int fftplanopt = 0) {
  int m = data.ncol();
  NumericMatrix res(n, m);
  cmvfft_c2r_t fn = (cmvfft_c2r_t) R_ExternalPtrAddr(fn_ptr);
  int n_ = n, m_ = m, opt_ = fftplanopt;
  fn(&n_, &m_, COMPLEX(data), REAL(res), &opt_);
  return res;
}
