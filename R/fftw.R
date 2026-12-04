# Closures over the fftwtools function pointers cached at load time
# (R/zzz.R), so callers do FFTs without touching the pointers themselves.
fftw_forward <- function(data, fftplanopt = 0L) fftw_r2c_(.fftw_ptrs$r2c, data, fftplanopt)
fftw_inverse <- function(data, n, fftplanopt = 0L) fftw_c2r_(.fftw_ptrs$c2r, data, n, fftplanopt)
